//! The import of a run's search strategy, made once per run (`-import_search_strategy`, line RG
//! item F2-4, review 2's R2-N3).
//!
//! The engine's import (`losat::web_adapter::import_strategy`) renders every query and subject
//! of the strategy as FASTA text. LOSAT Web reads the arguments of an argv again at each of its
//! entries (`start`, `validate`, `register_inputs`, `run`) and in several places of each, so that
//! an import for each reading was a full render of the strategy's sequences each time. The import
//! of a run is held here instead, where the run's state is: the arguments that it made, and the
//! texts, which `register_inputs` reads and `losat_web2_strategy` sends (`emit_inputs`), and which
//! each takes (`Supplied::take`) so that the adapter holds them no longer than that call.
//!
//! The import is a function of the argv's arguments and the strategy file's bytes: an entry is
//! the import of one argv and one registered file (or of a name that no file is registered under),
//! and a reading of the same argv and file takes a copy of its arguments (they carry the import's
//! warnings, which the engine's run writes first), or of its failure. The held import is the latest
//! one (a run that starts replaces it), and the end of the run (`end_run`) drops it. It is the
//! thread's: the host calls the ABI from one thread.

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::{Arc, Weak};

use losat::web_adapter::{Commands, RecordInterval};

use crate::emit::{emit, CHUNK, STREAM_RESPONSE, STREAM_STRATEGY_INPUTS};
use crate::run::{database_of, Program};
use crate::store::{ROLE_QUERY, ROLE_SUBJECT};

/// The queries and the subjects (FASTA bytes) that the strategy carries and the argv does not
/// override with its own `-query` or `-subject`: empty for an input that the strategy does not
/// give.
pub struct Texts {
    pub queries: Vec<u8>,
    pub subjects: Vec<u8>,
}

/// An import that failed: the engine's (`losat::web_adapter::ImportFailed`, one form for the
/// library and LOSAT Web), which holds the warnings that the command line posts before the error
/// and the error apart (`error`), the error archive that the command line's output holds for the
/// argv's `-outfmt` (NCBI's `PrintErrorArchive`: none for a value other than 11; `has_output`), and
/// NCBI's message of the error, which the command line posts where the run's messages go (the file
/// of TBLASTX's `-logfile`; `None` for LOSAT's own refusals).
pub use losat::web_adapter::ImportFailed as Failure;

/// The command line's standard error of the failed import `failure`, the warnings and then the
/// error (`ImportError::text`), for an entry that has no stream of messages: `validate`,
/// `register_inputs` and the parse of an argv.
pub fn failure_text(failure: &Failure) -> String {
    String::from_utf8_lossy(&failure.error.text()).into_owned()
}

/// The import of one argv over one registered strategy file.
struct Imported {
    words: Vec<String>,
    /// The registered file that was imported (`None`: no file is registered under the argv's name):
    /// an entry is for that file alone (a released file has no strong holder, and a file
    /// registered again is another one).
    file: Option<Weak<Vec<u8>>>,
    /// The arguments as the parser made them, before the import: what the texts are made from
    /// again, for a second reading of the inputs (`Supplied::take`).
    unapplied: Commands,
    program: Program,
    /// The arguments of the import, without the sequence texts, or the import's failure.
    command: Result<Commands, Failure>,
    /// The texts of the import, until a call takes them (`Supplied::take`).
    texts: RefCell<Option<Texts>>,
}

thread_local! {
    static HELD: RefCell<Option<Rc<Imported>>> = const { RefCell::new(None) };
    /// The imports made on this thread.
    #[cfg(test)]
    pub static IMPORTS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The engine's import of `command` over the strategy file `file` (`None`: no file is registered
/// under its name): the arguments of the strategy's program, and the texts of its queries and
/// subjects.
fn import_once(command: Commands, file: Option<&[u8]>) -> Result<(Commands, Texts), Failure> {
    #[cfg(test)]
    IMPORTS.with(|count| count.set(count.get() + 1));
    let applied = losat::web_adapter::import_strategy(command, file)?;
    Ok((
        applied.command,
        Texts {
            queries: applied.queries,
            subjects: applied.subjects,
        },
    ))
}

/// The import of the argv `words`, whose arguments `command` (parsed, with the strategy named)
/// name the registered strategy file `file` (`None`: none is registered under that name), over the
/// program `program` of the argv: the held one where it is for the same argv and file, else made
/// now (and the held one dropped before, so that the texts of two imports are never held
/// together). An import that fails is held too: each reading of the argv until its run ends meets
/// the same failure without a new import.
fn imported(
    words: &[&str],
    program: Program,
    command: Commands,
    file: Option<&Arc<Vec<u8>>>,
) -> Rc<Imported> {
    let held = HELD.with(|held| held.borrow().clone());
    if let Some(entry) = held {
        let same_file = match (&entry.file, file) {
            (Some(held), Some(file)) => held.upgrade().is_some_and(|held| Arc::ptr_eq(&held, file)),
            (None, None) => true,
            _ => false,
        };
        if same_file
            && entry
                .words
                .iter()
                .map(String::as_str)
                .eq(words.iter().copied())
        {
            return entry;
        }
    }
    end_run();
    let unapplied = command.clone();
    let (program, command, texts) = match import_once(command, file.map(|file| file.as_slice())) {
        // The strategy's program, which reads the inputs and runs
        // (`losat::web_adapter::program_of`).
        Ok((command, texts)) => match losat::web_adapter::program_of(&command) {
            Some(applied) => match Program::parse(applied.name()) {
                Ok(program) => (program, Ok(command), Some(texts)),
                Err(message) => (
                    program,
                    Err(Failure::losat_error(message.into_bytes())),
                    None,
                ),
            },
            None => (program, Ok(command), Some(texts)),
        },
        Err(failure) => (program, Err(failure), None),
    };
    let entry = Rc::new(Imported {
        words: words.iter().map(|word| word.to_string()).collect(),
        file: file.map(Arc::downgrade),
        unapplied,
        program,
        command,
        texts: RefCell::new(texts),
    });
    HELD.with(|held| *held.borrow_mut() = Some(entry.clone()));
    entry
}

/// The run of the held import ended (or its argv failed): the import and the texts it still holds
/// are dropped.
pub fn end_run() {
    let dropped = HELD.with(|held| held.borrow_mut().take());
    drop(dropped);
}

/// Whether this thread holds an import.
#[cfg(test)]
pub fn holds() -> bool {
    HELD.with(|held| held.borrow().is_some())
}

/// What the argv's import supplies to its run: the arguments and the program of the import, and
/// the strategy's inputs.
pub struct Supplied {
    imported: Rc<Imported>,
}

impl Supplied {
    /// The import of `words` over `file` (`imported`), once for the run; its failure, as often as
    /// the argv is read.
    pub fn of(
        words: &[&str],
        program: Program,
        command: Commands,
        file: Option<&Arc<Vec<u8>>>,
    ) -> Result<Self, Failure> {
        let imported = imported(words, program, command, file);
        match &imported.command {
            Ok(_) => Ok(Self { imported }),
            Err(failure) => Err(failure.clone()),
        }
    }

    /// The program that the strategy's arguments are of.
    pub fn program(&self) -> Program {
        self.imported.program
    }

    /// A copy of the arguments of the import, for one use: each use takes the import's warnings
    /// for itself.
    pub fn command(&self) -> Commands {
        match &self.imported.command {
            Ok(command) => command.clone(),
            // `of` gives an import that failed as its failure, never as a `Supplied`.
            Err(failure) => unreachable!("a supplied import failed: {}", failure_text(failure)),
        }
    }

    /// The texts of the strategy's queries and subjects, for the reading of the run's inputs
    /// (`register_inputs`) or for the host (`emit_inputs`): taken from the import, which then holds
    /// none. A second reading of the same import makes them again.
    pub fn take(&self) -> Result<Texts, String> {
        if let Some(texts) = self.imported.texts.borrow_mut().take() {
            return Ok(texts);
        }
        let file = self
            .imported
            .file
            .as_ref()
            .and_then(Weak::upgrade)
            .ok_or_else(|| {
                "the search strategy file was released before the run read its sequences"
                    .to_string()
            })?;
        import_once(self.imported.unapplied.clone(), Some(&file))
            .map(|(_, texts)| texts)
            .map_err(|failure| failure_text(&failure))
    }

    /// The database that the strategy names and the argv does not override.
    fn database(&self) -> Option<String> {
        if database_of(&self.imported.unapplied).is_some() {
            return None;
        }
        let command = self.imported.command.as_ref().ok()?;
        database_of(command).map(|name| name.to_string_lossy().into_owned())
    }

    /// The range that the strategy's queries are searched in, as `-query_loc` counts it (from 1,
    /// closed; no end: each record's last letter). `None` where the strategy has none, and where
    /// the argv gives `-query` or `-query_loc`: the import then takes none from the strategy.
    fn query_range(&self) -> Option<(usize, Option<usize>)> {
        let range = losat::web_adapter::import_query_range(self.imported.command.as_ref().ok()?)?;
        // The engine's reading of a bound that the strategy lacks, on a record without an end.
        match losat::web_adapter::record_interval(&range, usize::MAX) {
            RecordInterval::Letters { from, to } => {
                Some((from + 1, (to < usize::MAX - 1).then(|| to + 1)))
            }
            RecordInterval::Empty | RecordInterval::PastEnd => None,
        }
    }
}

/// The strategy file that `words` import, as `losat_web2_strategy` gives it: the *strategy* JSON on
/// stream 2, then the sequences that a run of `words` would read from the file, on stream 17 (the
/// texts that `register_inputs` reads in place of the host's bytes, `Supplied::take`). Nothing of
/// the import is held after the call; its error is the one that `validate` gives.
pub fn emit_inputs(words: &[&str]) -> Result<(), String> {
    let result = send_inputs(words);
    end_run();
    result
}

fn send_inputs(words: &[&str]) -> Result<(), String> {
    let (program, _, supplied) = crate::run::parse_imported(words)?;
    let supplied = supplied.ok_or_else(|| "the argv has no -import_search_strategy".to_string())?;
    let database = supplied.database();
    let range = supplied.query_range();
    let Texts { queries, subjects } = supplied.take()?;
    let mut response = format!(
        "{{\"program\":\"{}\",\"query\":{},\"query_range\":",
        program.name(),
        !queries.is_empty()
    );
    match range {
        Some((from, Some(to))) => response.push_str(&format!("[{from},{to}]")),
        Some((from, None)) => response.push_str(&format!("[{from},null]")),
        None => response.push_str("null"),
    }
    response.push_str(",\"subject\":");
    response.push_str(match (&database, subjects.is_empty()) {
        (Some(_), _) => "\"database\"",
        (None, false) => "\"sequences\"",
        (None, true) => "null",
    });
    response.push_str(",\"database\":");
    match &database {
        Some(name) => crate::json::string(&mut response, name),
        None => response.push_str("null"),
    }
    response.push('}');
    emit(STREAM_RESPONSE, response.as_bytes());
    send_text(ROLE_QUERY, queries);
    send_text(ROLE_SUBJECT, subjects);
    Ok(())
}

/// Sends `text` on stream 17 in frames of at most `CHUNK` bytes, and drops it.
fn send_text(role: u32, text: Vec<u8>) {
    let head = role.to_le_bytes();
    let most = CHUNK - head.len();
    let mut frame = Vec::with_capacity(head.len() + text.len().min(most));
    for part in text.chunks(most) {
        frame.clear();
        frame.extend_from_slice(&head);
        frame.extend_from_slice(part);
        emit(STREAM_STRATEGY_INPUTS, &frame);
    }
}
