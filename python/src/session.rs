//! A search session from Python: one open database (`api::Session`) that many calls search.
//!
//! # Whose turn it is
//!
//! `api::Session` searches one call at a time (`&mut self`), and its batches borrow it. Python has
//! neither rule, so the session lies in a slot (`Slot`) that a call takes it from ([`Turn`]) and
//! that gets it back when the call's `Turn` drops: at its end, its error, its signal or its panic.
//! A call that finds another thread's call running waits for it, as two threads that step one
//! `Batches` do. A call that finds a `Batches` of the session that has not ended is refused:
//! nothing says that its caller will go on, and the caller may be the same thread.
//!
//! # Why no two threads wait for each other
//!
//! - No thread waits with the GIL held: the wait for a turn (`Shared::take`, `Shared::close`) and
//!   the lock of a `Batches`' steps are inside `Python::detach`. So a call that has the turn and
//!   takes the GIL again (`run` without reports, which looks for signals between two batches)
//!   gets it.
//! - The slot's lock is held for a change of the slot only, never during a search, and what runs
//!   under it takes no other lock and no GIL. A thread with the GIL may lock it (a `Turn` that
//!   drops with its Python object).
//! - A thread that locks both locks the steps of a `Batches` first and the slot second
//!   (`search::Batches::step`); `Shared::close` lets the slot go before it locks the steps.
//! - Python code that runs inside a call (a signal handler, a finalizer, the object that
//!   `run_into` writes to) runs in the call's own thread: its call of the same session is refused
//!   (`Refusal::Nested`) and does not wait for itself.

use std::mem;
use std::path::PathBuf;
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError, Weak};
use std::thread::{self, ThreadId};

use losat::api::{self, Search};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedBytes;
use pyo3::types::{PyBytes, PyTuple};

use crate::columns::TableColumns;
use crate::search::{self, checked, Batches, Call, NamedQuery, NamedSubject, Steps};
use crate::{exception, Failure, Written};

/// Why a session does not take a call. These are uses of the object that Python allows and the
/// engine never sees, so they are Python's exceptions and not a `LosatError`.
#[derive(Clone, Copy, Debug)]
pub enum Refusal {
    /// The session is closed: `ValueError`, as of a closed file.
    Closed,
    /// A `Batches` of the session has not ended.
    BatchesOpen,
    /// The caller runs inside a call of the session: a signal handler, a finalizer or the object
    /// that `run_into` writes to.
    Nested,
}

impl From<Refusal> for PyErr {
    fn from(refusal: Refusal) -> Self {
        match refusal {
            Refusal::Closed => PyValueError::new_err("the session is closed"),
            Refusal::BatchesOpen => PyRuntimeError::new_err(
                "a Batches of this session has not ended: take it to its end or delete it before \
                 the next call",
            ),
            Refusal::Nested => {
                PyRuntimeError::new_err("the session was used from inside one of its own calls")
            }
        }
    }
}

/// Where the open database of a session is.
enum Slot {
    /// Here: no call runs.
    Idle(Box<api::Session>),
    /// With the call that this thread runs.
    Calling(ThreadId),
    /// With a `Batches` that has not ended. It owns its steps; when they go, the session comes back.
    Batches(Weak<Mutex<Steps>>),
    /// Nowhere: the session is closed. A call that still has the database closes it.
    Closed,
}

/// A session, which its Python object and its running calls share.
struct Shared {
    search: Search,
    /// The value of `-db`.
    database: String,
    slot: Mutex<Slot>,
    /// Told when a call ends or its `Batches` begins.
    call_ended: Condvar,
}

impl Shared {
    /// The slot. A thread that panics with the slot locked leaves it whole (each change is one
    /// assignment), so a poisoned lock says nothing.
    fn slot(&self) -> MutexGuard<'_, Slot> {
        self.slot.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The slot once no other thread's call runs. Called without the GIL.
    fn slot_between_calls(&self) -> Result<MutexGuard<'_, Slot>, Refusal> {
        let mut slot = self.slot();
        while let Slot::Calling(caller) = *slot {
            if caller == thread::current().id() {
                return Err(Refusal::Nested);
            }
            slot = self
                .call_ended
                .wait(slot)
                .unwrap_or_else(PoisonError::into_inner);
        }
        Ok(slot)
    }

    /// The session for one call of this thread. Called without the GIL.
    fn take(self: &Arc<Self>) -> Result<Turn, Refusal> {
        let mut slot = self.slot_between_calls()?;
        match mem::replace(&mut *slot, Slot::Calling(thread::current().id())) {
            Slot::Idle(session) => Ok(Turn {
                shared: Arc::clone(self),
                session: Some(session),
            }),
            other => {
                let refusal = match other {
                    Slot::Closed => Refusal::Closed,
                    _ => Refusal::BatchesOpen,
                };
                *slot = other;
                Err(refusal)
            }
        }
    }

    /// Leaves the session, which this thread's call took, with the steps of a `Batches`.
    fn leave_with(&self, steps: &Arc<Mutex<Steps>>) {
        *self.slot() = Slot::Batches(Arc::downgrade(steps));
        self.call_ended.notify_all();
    }

    /// Closes the database, after the call or the batch that another thread searches. A `Batches`
    /// that has not ended is closed with it. Called without the GIL.
    fn close(&self) -> Result<(), Refusal> {
        let held = mem::replace(&mut *self.slot_between_calls()?, Slot::Closed);
        if let Slot::Batches(steps) = held {
            // Without steps, the `Batches` is going away in another thread, and the database with
            // it.
            if let Some(steps) = steps.upgrade() {
                Steps::close(&steps);
            }
        }
        Ok(())
    }
}

/// The session while a call has it. Dropping it gives the session back, or closes the database
/// where the session was closed meanwhile.
pub struct Turn {
    shared: Arc<Shared>,
    /// `None` only while the `Turn` drops.
    session: Option<Box<api::Session>>,
}

impl Turn {
    pub fn session(&mut self) -> &mut api::Session {
        self.session.as_mut().expect("a turn holds its session")
    }

    /// The call of the session that searches `query`; `phi_pattern` as `search::run`'s.
    fn call(
        self,
        query: NamedQuery,
        phi_pattern: Option<PyBackedBytes>,
    ) -> Result<Call, api::Error> {
        let search = self.shared.search.clone();
        let subject = NamedSubject::Named(None, self.shared.database.clone());
        Call::read(search, query, subject, phi_pattern, Some(self))
    }
}

impl Drop for Turn {
    fn drop(&mut self) {
        let mut slot = self.shared.slot();
        // A closed session drops with `self`, after the lock.
        if !matches!(*slot, Slot::Closed) {
            if let Some(session) = self.session.take() {
                *slot = Slot::Idle(session);
            }
            self.shared.call_ended.notify_all();
        }
    }
}

/// `api::Session` for `Session` of `_api.py`. Each method is the function of its name in
/// `search.rs` without the search's words and its subject.
#[pyclass(frozen, module = "pylosat._pylosat")]
pub struct Session {
    shared: Arc<Shared>,
    /// What the opening wrote (`api::open_session`).
    diagnostics: Vec<u8>,
}

impl Session {
    fn take(&self, py: Python<'_>) -> PyResult<Turn> {
        Ok(py.detach(|| self.shared.take())?)
    }
}

#[pymethods]
impl Session {
    /// Opens `database` for the search of `program` with `argv`. An error carries the diagnostics
    /// written before it.
    #[new]
    fn new(py: Python<'_>, program: &str, argv: Vec<String>, database: String) -> PyResult<Self> {
        let mut diagnostics = Vec::new();
        let opened = py.detach(|| {
            let search = checked(program, &argv)?;
            let session = api::open_session(&search, &database, &mut diagnostics)?;
            Ok((search, session))
        });
        match opened {
            Ok((search, session)) => Ok(Self {
                shared: Arc::new(Shared {
                    search,
                    database,
                    slot: Mutex::new(Slot::Idle(Box::new(session))),
                    call_ended: Condvar::new(),
                }),
                diagnostics,
            }),
            Err(error) => Err(exception(Failure {
                error,
                written: Box::new(Written {
                    diagnostics,
                    ..Written::default()
                }),
            })),
        }
    }

    /// The opening's messages.
    #[getter]
    fn diagnostics<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.diagnostics)
    }

    #[pyo3(signature = (query, formats, phi_pattern=None, subject_rows=false, columns=None))]
    fn run<'py>(
        &self,
        py: Python<'py>,
        query: NamedQuery,
        formats: Vec<String>,
        phi_pattern: Option<PyBackedBytes>,
        subject_rows: bool,
        columns: Option<TableColumns>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let turn = self.take(py)?;
        let read = || turn.call(query, phi_pattern);
        search::outcome(py, read, formats, subject_rows, columns)
    }

    #[pyo3(signature = (query, outfmt, path, phi_pattern=None))]
    fn run_to_file<'py>(
        &self,
        py: Python<'py>,
        query: NamedQuery,
        outfmt: &str,
        path: PathBuf,
        phi_pattern: Option<PyBackedBytes>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let turn = self.take(py)?;
        search::report_file(py, || turn.call(query, phi_pattern), outfmt, path)
    }

    /// The turn stays that of this thread, which calls `output`, while the search runs on its own.
    #[pyo3(signature = (query, outfmt, output, phi_pattern=None))]
    fn run_into<'py>(
        &self,
        query: NamedQuery,
        outfmt: &str,
        output: &Bound<'py, PyAny>,
        phi_pattern: Option<PyBackedBytes>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let turn = self.take(output.py())?;
        search::report_into(|| turn.call(query, phi_pattern), outfmt, output)
    }

    /// The batches keep the session until they end or drop, also after this object is gone.
    #[pyo3(signature = (query, phi_pattern=None, subject_rows=false, columns=None))]
    fn batches(
        &self,
        py: Python<'_>,
        query: NamedQuery,
        phi_pattern: Option<PyBackedBytes>,
        subject_rows: bool,
        columns: Option<TableColumns>,
    ) -> PyResult<Batches> {
        let turn = self.take(py)?;
        let read = || turn.call(query, phi_pattern);
        let batches = Batches::start(py, read, subject_rows, columns)?;
        self.shared.leave_with(batches.steps());
        Ok(batches)
    }

    /// Closes the database; nothing to do for a closed session.
    fn close(&self, py: Python<'_>) -> PyResult<()> {
        Ok(py.detach(|| self.shared.close())?)
    }
}
