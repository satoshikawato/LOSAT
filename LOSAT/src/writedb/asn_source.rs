//! ASN.1 `Seq-entry` / `Bioseq-set` input source for `losat makeblastdb`
//! (`-input_type asn1_txt` and `-input_type asn1_bin`).
//!
//! NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:367-578
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:290-415
//! NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:725-1375,2800-3045,3928-4107

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::io::Read;

use super::asn_defline::{
    generate_asn_bioseq_title, is_autodef_options_user, lone_titles_without_index,
    make_asn_bioseq_title, no_ref_chain, AsnTitle, BioseqDescrs, BioseqShape, HandleKey, TitleAsks,
    TitleBioseq, TitleFlags, TseFeatureIndex,
};
use super::bioseq::SeqData;
use super::deflines::best_non_local_rank;
use super::fasta_source::pack::Ncbi4naBuilder;
use super::fasta_source::Warn;
use super::WriteDbError;
use crate::ncbi_exception::{main_diag_failbit, set_main_diag_failbit, NcbiException, ThrowSite};
use crate::objmgr::annot_index::{self, End, Refusal, Subject};
use crate::report::defline::flags::{mol_info, seq_repr};
use crate::report::diag_log::Posts;
use crate::report::serial::asn_ber_reader::BerReader;
use crate::report::serial::asn_input::{Names, TextInput, Utf8TagOnce};
use crate::report::serial::asn_text_reader::StreamSource;
use crate::report::serial::asn_types::read::{Built, ClassSet, ObjectStream, Post, ReadError};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;
use crate::report::serial::object_frame::UNASSIGNED_MEMBER;
use crate::seqid::label;
use crate::seqid::mask_handle::{mask_handle_key, TreeHandle};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::rank::{best_rank_score, find_best};
fn as_choice(val: &Value) -> Option<(usize, &Value)> {
    match val {
        Value::Choice(choice, inner) => Some((usize::from(*choice), inner.as_ref())),
        _ => None,
    }
}

fn as_choice_mut(val: &mut Value) -> Option<(usize, &mut Value)> {
    match val {
        Value::Choice(choice, inner) => Some((usize::from(*choice), inner.as_mut())),
        _ => None,
    }
}

fn as_list(val: &Value) -> Option<&[Value]> {
    match val {
        Value::List(items) => Some(items.as_slice()),
        _ => None,
    }
}

fn take_list(mut val: Option<Value>) -> Option<Vec<Value>> {
    match val.as_mut() {
        Some(Value::List(items)) => Some(std::mem::take(items)),
        _ => None,
    }
}

fn take_str(val: &mut Value) -> Option<Vec<u8>> {
    match val {
        Value::Str(bytes) => Some(std::mem::take(bytes)),
        _ => None,
    }
}

fn take_octets(val: &mut Value) -> Option<Vec<u8>> {
    match val {
        Value::Octets(bytes) => Some(std::mem::take(bytes)),
        _ => None,
    }
}

fn ncbi_err(site: ThrowSite, message: impl Into<Vec<u8>>) -> WriteDbError {
    WriteDbError::Exception(NcbiException::new(site, message))
}

fn require_literal_len(length: Option<u32>) -> Result<usize, WriteDbError> {
    length.map(|n| n as usize).ok_or_else(|| {
        WriteDbError::Exception(unassigned_member(
            "CSeq_literal::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-literal.length",
        ))
    })
}

/// ASN.1 serialization format of `-input_type asn1_txt` or `asn1_bin`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AsnFormat {
    Text,
    Binary,
}

/// Streaming reader of consecutive `Seq-entry` / `Bioseq-set` objects from one input stream,
/// with NCBI's registry of classes of the makeblastdb process (`Built`).
pub(crate) enum AsnStream<'a> {
    Text(ObjectStream<TextInput<StreamSource<&'a mut dyn Read>>, Vec<Post>, Built>),
    Binary(ObjectStream<BerReader<StreamSource<&'a mut dyn Read>>, Vec<Post>, Built>),
}

impl<'a> AsnStream<'a> {
    /// Opens an ASN.1 object stream over `input` in `format`, which reads with the run's registry
    /// of classes `built` (one per process: the run's other inputs and the definition lines of
    /// its Bioseqs go on with it, [`classes`](Self::classes), [`into_classes`](Self::into_classes)).
    pub(crate) fn new(input: &'a mut dyn Read, format: AsnFormat, built: Built) -> Self {
        let src = StreamSource::new(input, &[]);
        match format {
            AsnFormat::Text => {
                let mut stream = ObjectStream::text_with(src, Names::BIOSEQ, built);
                stream.track_autodef();
                AsnStream::Text(stream)
            }
            AsnFormat::Binary => {
                let mut stream = ObjectStream::binary_with(src, Names::BIOSEQ, built);
                stream.track_autodef();
                AsnStream::Binary(stream)
            }
        }
    }

    /// The registry of classes that the stream reads with, for the run's other readers while it
    /// is open (the definition lines of a Bioseq it read).
    pub(crate) fn classes(&mut self) -> &mut Built {
        match self {
            AsnStream::Text(stream) => stream.classes_mut(),
            AsnStream::Binary(stream) => stream.classes_mut(),
        }
    }

    /// The registry of classes that the stream read with, for the run's readers after it.
    pub(crate) fn into_classes(self) -> Built {
        match self {
            AsnStream::Text(stream) => stream.into_classes(),
            AsnStream::Binary(stream) => stream.into_classes(),
        }
    }

    /// Reads the next top-level object (`Bioseq-set` when the first non-whitespace byte is `'B'`
    /// or `'0'`, else `Seq-entry`), drains reader posts to `warn`, and constructs a
    /// [`SeqEntrySource`] (including `Unverified` marking and the object's join of its scope,
    /// `join_scope`, whose posts go to `warn`). Returns `Ok(None)` on clean EOF or top-level
    /// `CEofException::eEof`.
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:437-497,559-578
    pub(crate) fn next_source(
        &mut self,
        skip_unver: bool,
        warn: Warn<'_>,
        utf8_once: &mut Utf8TagOnce,
    ) -> Result<Option<SeqEntrySource>, WriteDbError> {
        let first = match self {
            AsnStream::Text(stream) => stream.skip_raw_spaces_and_peek(),
            AsnStream::Binary(stream) => stream.skip_raw_spaces_and_peek(),
        };
        let Some(ch) = first else {
            return Ok(None);
        };
        let is_set = matches!(ch, b'B' | b'0');
        let root = if is_set {
            named::BIOSEQ_SET
        } else {
            named::SEQ_ENTRY
        };
        let ((result, posts), saw_autodef) = match self {
            AsnStream::Text(stream) => (stream.read_object(root), stream.saw_autodef()),
            AsnStream::Binary(stream) => (stream.read_object(root), stream.saw_autodef()),
        };
        write_serial_posts(posts, warn, utf8_once);
        let value = match result {
            Ok(value) => value,
            Err(ReadError::Eof) => return Ok(None),
            Err(ReadError::Serial(e) | ReadError::Exception(e)) => {
                return Err(WriteDbError::Exception(e));
            }
            Err(ReadError::OutOfMemory) => return Err(WriteDbError::OutOfMemory),
            Err(ReadError::Std(what)) => return Err(WriteDbError::Std(what.to_string())),
            Err(ReadError::Unsupported(what)) => return Err(WriteDbError::Unsupported(what)),
        };
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:465-497
        // The entry's `CTypeIterator`s walk the types under a Seq-entry (`MayContainType`), which
        // builds each of their classes before the next entry is read.
        self.classes().note_set(&ClassSet::SEQ_ENTRY_WALK);
        SeqEntrySource::from_root(value, is_set, skip_unver, saw_autodef, warn).map(Some)
    }
}

/// Posts serial reader diagnostics in order, deduplicating warning 803.10 across the run.
pub(crate) fn write_serial_posts(posts: Vec<Post>, warn: Warn<'_>, utf8_once: &mut Utf8TagOnce) {
    for post in posts {
        if matches!(post, Post::Utf8Tag(_)) && !utf8_once.first() {
            continue;
        }
        let line = post.line(Some("makeblastdb"));
        warn(line.strip_suffix(b"\n").unwrap_or(&line));
    }
}

/// One element of an ASN.1 `Delta-ext` sequence, extracted with sequence data moved out of `Value`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum AsnDeltaItem {
    NullElement,
    LocNull,
    LocOther,
    LiteralNoData(Option<u32>),
    LiteralNcbi2na { length: Option<u32>, bytes: Vec<u8> },
    LiteralNcbi4na { length: Option<u32>, bytes: Vec<u8> },
    LiteralGap { length: Option<u32> },
    LiteralUnhandled,
}

/// A `CBioseq` yielded by [`SeqEntrySource::next_bioseq`] after `CDeflineGenerator` and
/// `s_GetTaxId`, ready for `CBuildDatabase::AddSequences`.
#[derive(Debug)]
pub(crate) struct AsnBioseq {
    pub(crate) ids: Vec<ParsedSeqId>,
    pub(crate) hist_old_id: Option<ParsedSeqId>,
    pub(crate) is_aa: bool,
    pub(crate) is_na: bool,
    pub(crate) length: u64,
    /// `Seq-inst.length` is omitted, and `length` is that of the Bioseq's sequence map, which
    /// the title took (`TseFeatureIndex::unset_length_turn`): `AddSequences` throws at
    /// `CBioseq::GetLength` for a Bioseq of the database's molecule type
    /// (`unset_inst_length`).
    pub(crate) unset_length: bool,
    pub(crate) seq_data: Option<SeqData>,
    pub(crate) delta: Option<Vec<AsnDeltaItem>>,
    pub(crate) binary_header: Option<Vec<u8>>,
    pub(crate) cfastareader_defline: Option<Vec<u8>>,
    pub(crate) title: Vec<u8>,
    /// The other titles that NCBI may make instead of `title` (`AsnTitle::alternatives`).
    pub(crate) title_alternatives: Vec<Vec<u8>>,
    /// The code of the order tie that gave them (`AsnTitle::pick_order`).
    pub(crate) title_pick_order: Option<&'static str>,
    pub(crate) descr_taxids: Vec<i32>,
}

impl AsnBioseq {
    /// `GetId().front()->AsFastaString()` (or `"Unknown"` when the Bioseq has no Seq-ids).
    pub(crate) fn first_id_fasta(&self) -> String {
        match self.ids.first() {
            Some(id) => {
                let mut out = Vec::new();
                label::fasta(id, &mut out);
                String::from_utf8_lossy(&out).into_owned()
            }
            None => "Unknown".to_string(),
        }
    }
}

/// Descriptors of an ancestor `Bioseq-set` along the parent chain of a `Bioseq`.
#[derive(Debug)]
struct SetNode {
    parent: Option<usize>,
    descr: Vec<Value>,
}

/// One `Bioseq` discovered during the depth-first pre-order walk of a top-level `Seq-entry`.
#[derive(Debug)]
struct BioseqSlot {
    parent_set: Option<usize>,
    unverified: bool,
    ids: Vec<ParsedSeqId>,
    descr: Vec<Value>,
    inst: Value,
}

/// `CSeqEntrySource`: holds one parsed top-level `Seq-entry` / `Bioseq-set` and yields its
/// Bioseqs one at a time while moving large sequence buffers out without cloning.
pub(crate) struct SeqEntrySource {
    sets: Vec<SetNode>,
    bioseqs: std::vec::IntoIter<BioseqSlot>,
    cursor: usize,
    skip_unver: bool,
    features: Option<Box<TseFeatureIndex>>,
    /// The Bioseqs that a reference chain reaches (`TseFeatureIndex::ref_targets`).
    ref_targets: HashSet<usize>,
    /// The descriptors of each Bioseq of `ref_targets` already yielded or skipped, as a later
    /// title reads them (`RefTarget`).
    ref_passed: RefCell<HashMap<usize, RefTarget>>,
}

/// The descriptors of a Bioseq of a reference chain that `SeqEntrySource` has passed: makeblastdb
/// has replaced each of its title descriptors with its generated title, or added one, before a
/// later title reads them (a Bioseq skipped as unverified keeps its own).
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:513-528
#[derive(Debug)]
struct RefTarget {
    parent_set: Option<usize>,
    descr: Vec<Value>,
}

impl SeqEntrySource {
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:466-497
    fn from_root(
        root: Value,
        is_set: bool,
        skip_unver: bool,
        saw_autodef: bool,
        warn: Warn<'_>,
    ) -> Result<Self, WriteDbError> {
        let ty = if is_set {
            named::BIOSEQ_SET
        } else {
            named::SEQ_ENTRY
        };
        let phase_i = join_scope(V::new(ty, &root), is_set, warn)?;
        let need_features = entry_needs_feature_index(&root, is_set);
        let mut sets = Vec::new();
        let mut bioseqs = Vec::new();
        let mut features = need_features.then(|| Box::new(TseFeatureIndex::default()));
        let mut ref_targets = HashSet::new();
        let segset_master = if need_features && saw_autodef {
            collect_tree_autodef(
                root,
                is_set,
                skip_unver,
                &mut sets,
                &mut bioseqs,
                features.as_deref_mut(),
            )
        } else {
            collect_tree::<false>(
                root,
                is_set,
                skip_unver,
                &mut sets,
                &mut bioseqs,
                features.as_deref_mut(),
            )
        };
        if let Some(features) = features.as_deref_mut() {
            populate_bioseq_ids(&bioseqs, features);
            if let Some(master) = segset_master {
                features.note_segset_master(master);
            }
            let bioseq_ids: Vec<&[ParsedSeqId]> =
                bioseqs.iter().map(|b| b.ids.as_slice()).collect();
            features.build_indices(&bioseq_ids);
            ref_targets = features.ref_targets();
            // NCBI's scope indexes the entry when it takes it, before any title, even for an entry
            // whose Bioseqs makeblastdb then skips (`found`): the master's segments between the
            // attach and phase I.
            // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:559-575
            // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_base_info.cpp:175-182
            for post in features.start_entry()? {
                warn(&post);
            }
        }
        phase_i.finish(warn)?;
        Ok(Self {
            sets,
            bioseqs: bioseqs.into_iter(),
            cursor: 0,
            skip_unver,
            features,
            ref_targets,
            ref_passed: RefCell::new(HashMap::new()),
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:499-548
    /// `CSeqEntrySource::GetNext`: skips marked unverified Bioseqs when `skip_unver` is true,
    /// runs `CDeflineGenerator::GenerateDefline` and `s_GetTaxId`, and returns the next Bioseq.
    pub(crate) fn next_bioseq(
        &mut self,
        warn: Warn<'_>,
    ) -> Result<Option<AsnBioseq>, WriteDbError> {
        for slot in self.bioseqs.by_ref() {
            let bio_idx = self.cursor;
            self.cursor += 1;
            if self.skip_unver && slot.unverified {
                if self.ref_targets.contains(&bio_idx) {
                    let target = RefTarget {
                        parent_set: slot.parent_set,
                        descr: slot.descr,
                    };
                    self.ref_passed.borrow_mut().insert(bio_idx, target);
                }
                continue;
            }
            return Ok(Some(self.materialize_bioseq(bio_idx, slot, warn)?));
        }
        Ok(None)
    }

    fn materialize_bioseq(
        &self,
        bio_idx: usize,
        mut slot: BioseqSlot,
        warn: Warn<'_>,
    ) -> Result<AsnBioseq, WriteDbError> {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:729-733
        // `x_SetFlags` calls `bsh.GetInst_Length()` before returning to `AddSequences`, throwing
        // `CUnassignedMember::eGet` where `Seq-inst.length` is omitted, unless a sequence map of
        // the Bioseq was built before: it then gives the map's length, or the throw of resolving
        // it without a scope (`TseFeatureIndex::unset_length_turn`).
        let (length, unset_length) = match slot.inst.member(member::seq_inst::LENGTH.index()) {
            Some(Value::Int(length)) => (*length as u64, false),
            _ => match self.features.as_deref() {
                Some(features) => match features.unset_length_turn(bio_idx)? {
                    Some(length) => (length, true),
                    None => return Err(unset_inst_length()),
                },
                None => return Err(unset_inst_length()),
            },
        };
        let repr = match slot.inst.member(member::seq_inst::REPR.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        let mol = match slot.inst.member(member::seq_inst::MOL.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        let shape = BioseqShape::of_parts(mol, repr, length);
        let BioseqShape { is_aa, is_na, .. } = shape;

        let ancestors = self.ancestor_descrs(slot.parent_set);
        let passed = self.ref_passed.borrow();
        let refs = |at: usize| self.ref_descrs(at, &passed);
        let AsnTitle {
            text: generated_title,
            alternatives: title_alternatives,
            pick_order: title_pick_order,
        } = generate_asn_bioseq_title(
            bio_idx,
            &TitleBioseq {
                ids: &slot.ids,
                bio_descr: &slot.descr,
                ancestors: &ancestors,
                inst: &slot.inst,
                shape,
                refs: &refs,
                flags: TitleFlags::default(),
            },
            self.features.as_deref(),
            warn,
        )?;
        drop(passed);
        if self.ref_targets.contains(&bio_idx) {
            let mut descr = slot.descr.clone();
            let title = || {
                Value::Choice(
                    u16::try_from(member::seqdesc::TITLE.index()).expect("a Seqdesc choice"),
                    Box::new(Value::Str(generated_title.clone())),
                )
            };
            let mut replaced = false;
            for desc in &mut descr {
                if matches!(desc, Value::Choice(c, _) if usize::from(*c) == member::seqdesc::TITLE.index())
                {
                    *desc = title();
                    replaced = true;
                }
            }
            if !replaced {
                descr.push(title());
            }
            let target = RefTarget {
                parent_set: slot.parent_set,
                descr,
            };
            self.ref_passed.borrow_mut().insert(bio_idx, target);
        }

        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:520-532
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:605-613
        // `s_HasTitle`: NCBI overwrites every title descriptor of the Bioseq with the generated
        // title, or appends one where it has none, and `x_BuildDeflinesFromBioseq` takes the last
        // title descriptor: the generated title. No reader below reads a title descriptor.
        let title = generated_title;

        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:534-541
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:441-489,608-640,1737-1765
        // Single pass over the Bioseq's own descriptors for taxids, `ASN1_BlastDefLine`, and
        // `CFastaReader`; walks ancestor sets only when the Bioseq itself had no `org`/`source`.
        let (binary_header, cfastareader_defline, descr_taxids) =
            scan_bioseq_slot_descrs(&slot.descr, &ancestors);
        let hist_old_id = slot
            .inst
            .member(member::seq_inst::HIST.index())
            .and_then(|hist| extract_hist_old_id(hist, &slot.ids));

        // Move `Seq-data` / `Delta-ext` buffers out of `Value` without cloning.
        let seq_data = slot
            .inst
            .take_member(member::seq_inst::SEQ_DATA.index())
            .map(value_to_seq_data);
        let delta = if seq_data.is_none() {
            slot.inst
                .take_member(member::seq_inst::EXT.index())
                .and_then(extract_delta_ext)
        } else {
            None
        };

        Ok(AsnBioseq {
            ids: slot.ids,
            hist_old_id,
            is_aa,
            is_na,
            length,
            unset_length,
            seq_data,
            delta,
            binary_header,
            cfastareader_defline,
            title,
            title_alternatives,
            title_pick_order,
            descr_taxids,
        })
    }

    /// The descriptors of Bioseq `at` of a reference chain (`TseFeatureIndex::ref_chain`) as a
    /// title reads them: those of a Bioseq passed from `passed` (`ref_targets` holds every
    /// Bioseq a chain may reach), of one still to come from its slot.
    fn ref_descrs<'s>(
        &'s self,
        at: usize,
        passed: &'s HashMap<usize, RefTarget>,
    ) -> BioseqDescrs<'s> {
        let (own, parent) = match passed.get(&at) {
            Some(target) => (target.descr.as_slice(), target.parent_set),
            None => {
                let slot = at
                    .checked_sub(self.cursor)
                    .and_then(|k| self.bioseqs.as_slice().get(k))
                    .expect("a Bioseq of a reference chain is passed or to come");
                (slot.descr.as_slice(), slot.parent_set)
            }
        };
        BioseqDescrs {
            own,
            sets: self.ancestor_descrs(parent),
        }
    }

    fn ancestor_descrs(&self, mut parent: Option<usize>) -> Vec<&[Value]> {
        let mut out = Vec::new();
        while let Some(idx) = parent {
            out.push(self.sets[idx].descr.as_slice());
            parent = self.sets[idx].parent;
        }
        out
    }
}

/// Where LOSAT ends the titles of a Bioseq of a request (`lone_bioseq_titles`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LoneTitleEnd {
    /// A descriptor stated as NULL, which NCBI's generator dereferences.
    NullDescriptor,
    /// An end or a refusal of LOSAT's makeblastdb at the same Bioseq as a Seq-entry of its own
    /// (the object manager's step over its annotations, or its title), or a title that NCBI
    /// picks by the order of Seq-id handles in memory (`AsnTitle::alternatives`).
    Makeblastdb,
    /// A title that asks the features of the Bioseq (`asn_defline::titles_ask_features`: one
    /// made of the record, or a protein heading whose title ends in its organism) where its
    /// annotations hold a Seq-table whose rows NCBI's object manager makes into features
    /// (`annot_index::is_good_feat_table`), which the TSE feature index does not record, and
    /// those rows can answer the question (`FeatureTables`).
    FeatureTable,
}

impl LoneTitleEnd {
    /// LOSAT's reason for the end, after "a Bioseq" or "a PSSM query", which the caller raises
    /// only where the report uses the title.
    pub(crate) fn reason(self) -> &'static str {
        match self {
            LoneTitleEnd::NullDescriptor => "with a descriptor stated as NULL",
            LoneTitleEnd::Makeblastdb => {
                "whose title LOSAT's makeblastdb does not make either (it refuses that Bioseq \
                 as an entry of its own, or ends there)"
            }
            LoneTitleEnd::FeatureTable => {
                "whose title NCBI BLAST+ may make with the features of a Seq-table in its \
                 annot (LOSAT does not read those features yet)"
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:466-548
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
/// The titles that NCBI's formatters make of the Bioseq `bio` (its Seq-ids `ids`) of a request:
/// an archive's `-subject` or query Bioseq, which their scope holds as a Seq-entry of its own.
/// They are makeblastdb's title of that Seq-entry (`SeqEntrySource`, `make_asn_bioseq_title`),
/// with the flags 0 for the alignment heading and `fLeavePrefixSuffix` for the description
/// table; their posts are not written, as the formatters' other titles write none. One input
/// makes both titles without a feature index (`lone_titles_without_index`) unless the index can
/// answer them (`BioseqReads::index_answers`): they are made then with the index that makeblastdb
/// builds (`lone_index_titles`). They end where a title asks the features of a Bioseq whose
/// annotations hold a Seq-table of them that can answer it (`LoneTitleEnd::FeatureTable`); a
/// Bioseq that keeps its title asks none, but for a protein heading whose title ends in its
/// organism, which asks the source of its CDS (`FeatureTables::source_via_cds`). Where only that
/// index tells whether the rows can answer it (`TableRows::asks_index`), it is built once, before
/// the titles, and makes them where it answers them. A PSSM's query Bioseq of `-in_pssm` is
/// titled here as well, of the value its PSSM reader rebuilds without letters
/// (`PssmQuery::bioseq_value_without_letters`).
pub(crate) fn lone_bioseq_titles(
    bio: &Value,
    ids: &[ParsedSeqId],
) -> Result<crate::report::defline::BioseqTitles, LoneTitleEnd> {
    let lone = BioseqReads::of(bio);
    // The index exists only where makeblastdb builds it (`entry_needs_feature_index` of the
    // Seq-entry of the Bioseq alone).
    let built = lone
        .table_rows
        .filter(|rows| rows.asks_index() && bioseq_needs_feature_index(bio, false))
        .map(|_| lone_index_source(bio));
    let index = built
        .as_ref()
        .and_then(|source| source.as_ref().ok())
        .and_then(|source| source.features.as_deref());
    let titles = lone_titles_without_index(
        ids,
        lone.descr,
        lone.inst,
        lone.shape,
        lone.table_rows.map(|rows| rows.answers(index)),
        |has_autodef| lone.index_answers(bio, has_autodef),
    )?;
    match (titles, built) {
        (Some(titles), _) => Ok(titles),
        (None, Some(source)) => source_titles(&source?, lone.shape),
        (None, None) => lone_index_titles(bio, lone.shape),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4060
/// What NCBI's formatters ask of the annotations of the Bioseq `bio` (its Seq-ids `ids`) of a
/// request as they make a title of [`lone_bioseq_titles`]: the alignment heading's, or the
/// description table's (`description`). The one owner of that question.
pub(crate) fn lone_title_asks<'i>(
    bio: &Value,
    ids: impl Iterator<Item = &'i ParsedSeqId>,
    description: bool,
) -> TitleAsks {
    // Any generator keeps a title that no other descriptor can change.
    if let Some(Value::List(descr)) = bio.member(member::bioseq::DESCR.index()) {
        let title = |desc: &Value| match desc {
            Value::Choice(at, text) if usize::from(*at) == member::seqdesc::TITLE.index() => {
                matches!(&**text, Value::Str(text) if text.iter().any(|b| !b".,;~ ".contains(b)))
            }
            _ => false,
        };
        if !descr.is_empty() && descr.iter().all(title) {
            return TitleAsks::Nothing;
        }
    }
    let lone = BioseqReads::of(bio);
    let ids: Vec<ParsedSeqId> = ids.cloned().collect();
    super::asn_defline::lone_title_asks(&ids, lone.descr, lone.inst, lone.shape, description)
}

/// The titles of `lone_bioseq_titles` of the Bioseq `bio` (its shape `shape`) with the TSE
/// feature index that makeblastdb builds (`lone_index_source`).
fn lone_index_titles(
    bio: &Value,
    shape: BioseqShape,
) -> Result<crate::report::defline::BioseqTitles, LoneTitleEnd> {
    source_titles(&lone_index_source(bio)?, shape)
}

/// The Seq-entry source of a copy of the Bioseq `bio` without the letters of its `seq-data`
/// (`lone_entry`) as makeblastdb reads it, with its TSE feature index where makeblastdb builds
/// one, its `AutodefOptions` capture on.
fn lone_index_source(bio: &Value) -> Result<SeqEntrySource, LoneTitleEnd> {
    let mut quiet = |_: &[u8]| {};
    SeqEntrySource::from_root(lone_entry(bio), false, false, true, &mut quiet)
        .map_err(|_| LoneTitleEnd::Makeblastdb)
}

/// The titles of `lone_bioseq_titles` of the Bioseq of the Seq-entry source `source` of a Bioseq
/// alone (`lone_index_source`), its shape `shape`.
fn source_titles(
    source: &SeqEntrySource,
    shape: BioseqShape,
) -> Result<crate::report::defline::BioseqTitles, LoneTitleEnd> {
    let Some(slot) = source.bioseqs.as_slice().first() else {
        return Err(LoneTitleEnd::Makeblastdb);
    };
    slot_titles(
        &slot.ids,
        &slot.descr,
        &slot.inst,
        shape,
        source.features.as_deref(),
    )
}

/// What the titles of a Bioseq read of it (`of`): of a request's Bioseq as a Seq-entry of its
/// own (`lone_bioseq_titles`) and of a query Bioseq in its entry (`QueryEntryRule::bioseq`, whose
/// title and FASTA definition line take its `inst`, shape and length from here).
pub(crate) struct BioseqReads<'a> {
    /// Its descriptors.
    pub(crate) descr: &'a [Value],
    /// Its `inst`.
    pub(crate) inst: &'a Value,
    /// The shape of its `inst` (`BioseqShape::of_parts`; the length 0 where it is unset or does
    /// not fit).
    pub(crate) shape: BioseqShape,
    /// Its `Seq-inst.length`, when set.
    pub(crate) length: Option<i64>,
    /// Whether its annotations hold a feature that the TSE feature index records
    /// (`asn_defline::annots_record_features`).
    features: bool,
    /// What the Seq-tables of its annotations whose rows NCBI's object manager makes into
    /// features (`annot_index::is_good_feat_table`), which the TSE feature index does not record,
    /// hold of the rows that its titles may read (`TableRows`); `None` where they hold none.
    table_rows: Option<TableRows>,
    /// Whether NCBI's `CSeqMap` of it is made of its letters alone, which reach no other Bioseq
    /// and throw nothing (`TseFeatureIndex::record_bioseq`): a `seq-data`, a length, no `ext`,
    /// and a repr other than `seg`, `ref`, `map` and `delta`, whose titles read the map
    /// (`suffix_map_walk`, `segseq_info_via_cds`, the `ref` chain of `resolve_references`).
    map_of_letters: bool,
}

impl<'a> BioseqReads<'a> {
    /// What the titles read of the Bioseq `bio`, whose `inst` the reader has set: its members and
    /// those of its `inst`, each read in one pass.
    pub(crate) fn of(bio: &'a Value) -> Self {
        let (mut descr, mut inst, mut features, mut table_rows): (
            &[Value],
            Option<&Value>,
            bool,
            Option<TableRows>,
        ) = (&[], None, false, None);
        if let Value::Sequence(members) = bio {
            for (position, value) in members {
                let position = usize::from(*position);
                if position == member::bioseq::DESCR.index() {
                    if let Value::List(items) = value {
                        descr = items;
                    }
                } else if position == member::bioseq::INST.index() {
                    inst = Some(value);
                } else if position == member::bioseq::ANNOT.index() {
                    if let Value::List(annots) = value {
                        features = crate::writedb::asn_defline::annots_record_features(annots);
                        table_rows = TableRows::of(annots);
                    }
                }
            }
        }
        let inst = inst.expect("a Bioseq's inst, which the reader sets");
        let (mut mol, mut repr, mut length) = (0, 0, None);
        let (mut letters, mut ext) = (false, false);
        if let Value::Sequence(members) = inst {
            for (position, value) in members {
                let position = usize::from(*position);
                if position == member::seq_inst::REPR.index() {
                    if let Value::Enum(v) = value {
                        repr = *v;
                    }
                } else if position == member::seq_inst::MOL.index() {
                    if let Value::Enum(v) = value {
                        mol = *v;
                    }
                } else if position == member::seq_inst::LENGTH.index() {
                    length = Some(V::new(member::seq_inst::LENGTH.ty, value).int());
                } else if position == member::seq_inst::SEQ_DATA.index() {
                    letters = true;
                } else if position == member::seq_inst::EXT.index() {
                    ext = true;
                }
            }
        }
        let map_of_letters = length.is_some()
            && !matches!(
                repr,
                seq_repr::SEG | seq_repr::REF | seq_repr::MAP | seq_repr::DELTA
            )
            && letters
            && !ext;
        BioseqReads {
            descr,
            inst,
            shape: BioseqShape::of_parts(
                mol,
                repr,
                length.and_then(|n| u64::try_from(n).ok()).unwrap_or(0),
            ),
            length,
            features,
            table_rows,
            map_of_letters,
        }
    }

    /// Whether the TSE feature index of the Bioseq `bio` as a Seq-entry of its own
    /// (`lone_entry`) can answer its titles otherwise than no index does: makeblastdb builds it
    /// (`bioseq_needs_feature_index`), and the Bioseq has an `AutodefOptions` descriptor
    /// (`has_autodef`: the index's capture makes the AutoDef title), a feature that the index
    /// records (`features`: every other title query of the index reads the recorded features of
    /// the TSE, those of the Bioseq alone here, and the Seq-ids that other annotations add only
    /// to find the Bioseq of such a feature's location), or a sequence map other than its letters
    /// (`map_of_letters`). A Seq-table of features (`table_rows`) ends the titles that ask
    /// the features first where its rows can answer them (`LoneTitleEnd::FeatureTable`); titles
    /// that ask none, or ask what no row answers, read the index alike with or without its rows.
    fn index_answers(&self, bio: &Value, has_autodef: bool) -> bool {
        (has_autodef || self.index_reads()) && bioseq_needs_feature_index(bio, false)
    }

    /// Whether the index reads more of the Bioseq than its descriptors (`index_answers`): a
    /// feature that it records or a sequence map other than its letters.
    fn index_reads(&self) -> bool {
        self.features || !self.map_of_letters
    }
}

/// What the Seq-tables of features of a Bioseq's annotations (`feature_table`), which the TSE
/// feature index does not record, can answer of the questions that its titles ask the features
/// (`asn_defline::titles_ask_features`). A question that reads no row of theirs has the answer
/// that the Bioseq has without them.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FeatureTables {
    /// Whether their rows can change the taxname that `x_GetSourceFeatViaCDS` gives the organism
    /// suffix of a protein's title (`TableRows::answers`).
    pub(crate) source_via_cds: bool,
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2097,3393-3404
// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1100-1225,2558-2580
/// What the Seq-tables of features of a Bioseq's annotations (`feature_table`) hold of the rows
/// that `x_GetSourceFeatViaCDS` may read: it takes the CDS whose product is the Bioseq
/// (`GetCDSForProduct`), then the source feature over that CDS that `GetBestOverlappingFeat`
/// ranks first, table rows among the others by their places, and gives the title that source's
/// taxname where it sets one. LOSAT reads no row, so a table of CDS rows counts whatever its
/// rows' products are.
#[derive(Clone, Copy, Debug)]
struct TableRows {
    /// Whether a table holds rows of CDS features.
    cds: bool,
    /// Where a table holds rows of source features and the annotations a CDS with a product in a
    /// feature table (`asn_defline::annots_hold_product_cds`): whether a column of such a table
    /// may set the taxname of the rows' organism (`annot_index::table_may_set_feat_field`).
    source: Option<bool>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_table_info.cpp:827-933
/// The field of a source feature that names the taxname of its organism, as a column of a
/// Seq-table names it (`CSeqTableSetAnyFeatField`).
const TAXNAME_FIELD: &[u8] = b"data.biosrc.org.taxname";

impl TableRows {
    /// What the Seq-tables of features of the Seq-annots `annots` of a Bioseq hold; `None` where
    /// they hold none.
    fn of(annots: &[Value]) -> Option<Self> {
        let (mut any, mut cds, mut source, mut taxname) = (false, false, false, false);
        for table in annots.iter().filter_map(feature_table) {
            any = true;
            cds |= table_rows_are(table, CDREGION_TYPE, CDREGION_SUBTYPE);
            if table_rows_are(table, BIOSRC_TYPE, BIOSRC_SUBTYPE) {
                source = true;
                taxname |= annot_index::table_may_set_feat_field(table, TAXNAME_FIELD);
            }
        }
        any.then(|| TableRows {
            cds,
            source: (source && crate::writedb::asn_defline::annots_hold_product_cds(annots))
                .then_some(taxname),
        })
    }

    /// Whether only the TSE feature index of the Bioseq tells what the rows answer (`answers`):
    /// rows of source features beside a CDS with a product, and no rows of CDS features.
    fn asks_index(self) -> bool {
        !self.cds && self.source.is_some()
    }

    /// What the rows can answer, given the TSE feature index of the Bioseq alone (index 0) where
    /// they ask it (`asks_index`) and makeblastdb builds it; without that index they count. Rows
    /// of CDS features may hold the CDS for the Bioseq. Rows of source features count where a CDS
    /// of the `ftable` annotations has the Bioseq as its product, and a column may set their
    /// taxname or a source feature of those annotations names one, which the rows out-rank or not
    /// by their places. Without such a CDS `x_GetSourceFeatViaCDS` reads no source; without either
    /// taxname no source over the CDS sets one, rows or not, and the title keeps the taxname that
    /// the index gives it.
    fn answers(self, index: Option<&TseFeatureIndex>) -> FeatureTables {
        FeatureTables {
            source_via_cds: self.cds
                || self.source.is_some_and(|taxname| {
                    index.is_none_or(|index| {
                        index.has_cds_for_product(0) && (taxname || index.has_source_taxname())
                    })
                }),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:65-123
// NCBI reference (598d8ae6): c++/include/objects/seqfeat/SeqFeatData.hpp:134,225
// The `SeqFeatData` choices of a CDS and a source feature (`e_Cdregion` 3, `e_Biosrc` 20: the
// places of `cdregion` and `biosrc` in the CHOICE, after `e_not_set` 0), and their subtypes
// (`eSubtype_cdregion`, `eSubtype_biosrc`).
const CDREGION_TYPE: i64 = 3;
const BIOSRC_TYPE: i64 = 20;
const CDREGION_SUBTYPE: i64 = 3;
const BIOSRC_SUBTYPE: i64 = 94;

// NCBI reference (598d8ae6): c++/src/objmgr/seq_table_info.cpp:954-963
// NCBI reference (598d8ae6): c++/src/objmgr/annot_type_index.cpp:76-105,153-188
/// Whether the rows of the Seq-table of features `table` are those that a feature iterator of
/// the type `feat_type` (its one subtype `subtype`) finds: the annotation index keeps a row
/// under its table's `feat-subtype` where the table sets one (every subtype of a good table has
/// a type, SeqFeatData.cpp:697-744), else under its `feat-type`.
fn table_rows_are(table: V<'_>, feat_type: i64, subtype: i64) -> bool {
    match table.get(member::seq_table::FEAT_SUBTYPE) {
        Some(set) => set.int() == subtype,
        None => table.field(member::seq_table::FEAT_TYPE).int() == feat_type,
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:474-500
/// The Seq-table of the Seq-annot `annot` where its rows are made into features by NCBI's object
/// manager (`x_InitFeatTable`, `annot_index::is_good_feat_table`).
fn feature_table(annot: &Value) -> Option<V<'_>> {
    use member::seq_annot::data::SEQ_TABLE;
    match annot.member(member::seq_annot::DATA.index()) {
        Some(Value::Choice(variant, table)) if usize::from(*variant) == SEQ_TABLE.index() => {
            let table = V::new(SEQ_TABLE.ty, table);
            annot_index::is_good_feat_table(table).then_some(table)
        }
        _ => None,
    }
}

/// The titles of `lone_bioseq_titles` of the Bioseq of a Seq-entry of its own (index 0).
fn slot_titles(
    ids: &[ParsedSeqId],
    descr: &[Value],
    inst: &Value,
    shape: BioseqShape,
    index: Option<&TseFeatureIndex>,
) -> Result<crate::report::defline::BioseqTitles, LoneTitleEnd> {
    use crate::report::defline::{BioseqTitles, Defline, UnknownEncoding};
    let mut quiet = |_: &[u8]| {};
    let mut title =
        |leave_prefix_suffix: bool| -> Result<Result<Defline, UnknownEncoding>, LoneTitleEnd> {
            let made = make_asn_bioseq_title(
                0,
                &TitleBioseq {
                    ids,
                    bio_descr: descr,
                    ancestors: &[],
                    inst,
                    shape,
                    refs: &no_ref_chain,
                    flags: TitleFlags {
                        leave_prefix_suffix,
                        fasta_format: false,
                    },
                },
                index,
                &mut quiet,
            )
            .map_err(|_| LoneTitleEnd::Makeblastdb)?;
            if !made.alternatives.is_empty() {
                return Err(LoneTitleEnd::Makeblastdb);
            }
            Ok(made
                .defline
                .map(|(text, reads_past_end)| Defline {
                    text,
                    reads_past_end,
                })
                .map_err(|()| UnknownEncoding))
        };
    let heading = title(false)?;
    let description = title(true)?;
    Ok(BioseqTitles::new(heading, description))
}

/// The Seq-entry `seq` of a copy of the Bioseq `bio` without its letters (`without_letters`).
fn lone_entry(bio: &Value) -> Value {
    Value::Choice(
        member::seq_entry::SEQ.index() as u16,
        Box::new(without_letters(bio)),
    )
}

/// What decides whether a query entry of `-import_search_strategy` (a Seq-entry that
/// `CFastaOstream` adds to a scope of its own) takes the TSE feature index that makeblastdb builds
/// for it (`index`), read in the import's one walk of the entry
/// (`report::archive::read::queries::entry_bioseqs`, the order of `CBioseq_CI`): each set (`set`)
/// and Bioseq (`bioseq`) of the entry once, as it is walked, with the number of sets above it.
/// The entry takes the index where makeblastdb builds one (`builds`: the rule of
/// `entry_needs_feature_index`) and it can answer a title of one of the entry's Bioseqs otherwise
/// than no index does (`answers`): the rule of a Bioseq that is an entry of its own
/// (`BioseqReads::index_answers`) over every Bioseq and set of the entry. That is a Bioseq whose
/// sequence map is other than its letters or that has a feature the index records
/// (`BioseqReads::index_reads`), a set with such a feature (`annots_record_features`), an
/// `AutodefOptions` user object among the descriptors of a Bioseq or a set (the index's capture
/// makes the AutoDef title), or a `segset` (`TseFeatureIndex::start_entry` reads its master).
/// Elsewhere each `DeflineFeatures` answer of the index is that of no index, and the index's
/// passes reach no other Bioseq: the walk of a map of letters reaches the Bioseq alone, and the
/// index holds no feature to find there. Each part is read until it holds; the rule allocates
/// nothing.
#[derive(Default)]
pub(crate) struct QueryEntryRule {
    /// Whether makeblastdb builds the index for what has been walked.
    builds: bool,
    /// Whether the index answers a title of what has been walked otherwise than no index does.
    answers: bool,
    /// The depth of the outermost open set walked that has a source descriptor (a protein below
    /// it builds the index: `bioseq_needs_feature_index`).
    source_at: Option<usize>,
}

impl QueryEntryRule {
    /// Reads the Bioseq-set `set` of the entry, `depth` sets below its top.
    pub(crate) fn set(&mut self, set: &Value, depth: usize) {
        const SEGSET: i32 = 2;
        self.leave(depth);
        if !self.builds {
            match set_needs_feature_index(set) {
                SetIndexNeed::Builds => self.builds = true,
                SetIndexNeed::Source(source) => {
                    if source && self.source_at.is_none() {
                        self.source_at = Some(depth);
                    }
                }
            }
        }
        if !self.answers {
            self.answers = matches!(
                set.member(member::bioseq_set::CLASS.index()),
                Some(Value::Enum(SEGSET))
            ) || set
                .member(member::bioseq_set::DESCR.index())
                .and_then(as_list)
                .is_some_and(has_autodef_options)
                || set
                    .member(member::bioseq_set::ANNOT.index())
                    .and_then(as_list)
                    .is_some_and(crate::writedb::asn_defline::annots_record_features);
        }
    }

    /// Reads the Bioseq `bio` of the entry, `depth` sets below its top: what its titles read of it.
    pub(crate) fn bioseq<'a>(&mut self, bio: &'a Value, depth: usize) -> BioseqReads<'a> {
        self.leave(depth);
        let reads = BioseqReads::of(bio);
        if !self.builds {
            self.builds = bioseq_needs_feature_index(bio, self.source_at.is_some());
        }
        if !self.answers {
            self.answers = reads.index_reads() || has_autodef_options(reads.descr);
        }
        reads
    }

    /// Closes the sets walked `depth` or more sets below the top: the entry walked next, `depth`
    /// sets below it, is in none of them (the walk is depth first, each set before its entries).
    fn leave(&mut self, depth: usize) {
        if self.source_at.is_some_and(|at| at >= depth) {
            self.source_at = None;
        }
    }

    /// The index of the entry `entry` walked, its `AutodefOptions` capture on, built of a copy of
    /// the entry whose Bioseqs have no letters (`entry_without_letters`): `None` where the entry
    /// takes none, `Err` where LOSAT's makeblastdb ends at the entry. Its Bioseqs are those of
    /// the entry in the order of `CBioseq_CI`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3365-3370
    pub(crate) fn index(
        &self,
        entry: &Value,
    ) -> Result<Option<Box<TseFeatureIndex>>, WriteDbError> {
        if !(self.builds && self.answers) {
            return Ok(None);
        }
        let mut quiet = |_: &[u8]| {};
        let copy = entry_without_letters(entry);
        let source = SeqEntrySource::from_root(copy, false, false, true, &mut quiet)?;
        Ok(source.features)
    }
}

/// Whether the descriptors `descrs` hold an `AutodefOptions` user object.
fn has_autodef_options(descrs: &[Value]) -> bool {
    descrs.iter().any(|desc| {
        as_choice(desc).is_some_and(|(choice, user)| {
            choice == member::seqdesc::USER.index() && is_autodef_options_user(user)
        })
    })
}

/// A copy of the Seq-entry `entry` whose Bioseqs are `without_letters`, made from a list on the
/// heap: the sets of an entry nest to any depth (the reader reads any depth), so a copy of each
/// set inside the copy of the set that holds it would recurse as deep as they nest.
fn entry_without_letters(entry: &Value) -> Value {
    /// What is left to copy: an entry, or a set (of the Seq-entry choice) whose entries are the
    /// last `entries` copies made.
    enum Step<'a> {
        Entry(&'a Value),
        Set(u16, &'a Value, usize),
    }
    let mut todo = vec![Step::Entry(entry)];
    // The copies made that no set holds yet, in the order of their entries.
    let mut made = Vec::new();
    while let Some(step) = todo.pop() {
        match step {
            Step::Entry(Value::Choice(choice, bio))
                if usize::from(*choice) == member::seq_entry::SEQ.index() =>
            {
                made.push(Value::Choice(*choice, Box::new(without_letters(bio))));
            }
            Step::Entry(Value::Choice(choice, set)) => {
                match set.member(member::bioseq_set::SEQ_SET.index()) {
                    Some(Value::List(entries)) => {
                        todo.push(Step::Set(*choice, set, entries.len()));
                        todo.extend(entries.iter().rev().map(Step::Entry));
                    }
                    _ => made.push(Value::Choice(*choice, set.clone())),
                }
            }
            Step::Entry(other) => made.push(other.clone()),
            Step::Set(choice, set, entries) => {
                let mut entries = Some(Value::List(made.split_off(made.len() - entries)));
                let set = copy_members(set, |at, value| {
                    if at == member::bioseq_set::SEQ_SET.index() {
                        if let Some(entries) = entries.take() {
                            return entries;
                        }
                    }
                    value.clone()
                });
                made.push(Value::Choice(choice, Box::new(set)));
            }
        }
    }
    made.pop().expect("the copy of the entry")
}

/// A copy of `value` (a SEQUENCE) whose members are `copy` of them (`copy(position, member)`).
fn copy_members(value: &Value, mut copy: impl FnMut(usize, &Value) -> Value) -> Value {
    match value {
        Value::Sequence(members) => Value::Sequence(
            members
                .iter()
                .map(|(position, member)| (*position, copy(usize::from(*position), member)))
                .collect(),
        ),
        other => other.clone(),
    }
}

/// A copy of the Bioseq `bio` whose `seq-data`, and the `seq-data` of each literal of a `delta`
/// ext, keep their choice and type but no letters: the index and the titles read the choice
/// alone (`record_bioseq`, `literal_is_gap`, `count_seq_map_gaps`), so the letters of a long
/// Bioseq are not copied.
fn without_letters(bio: &Value) -> Value {
    let no_letters = |data: &Value| match data {
        Value::Choice(choice, letters) => Value::Choice(
            *choice,
            Box::new(match letters.as_ref() {
                Value::Octets(_) => Value::Octets(Vec::new()),
                Value::Str(_) => Value::Str(Vec::new()),
                other => other.clone(),
            }),
        ),
        other => other.clone(),
    };
    let literal_without_letters = |piece: &Value| match piece {
        Value::Choice(choice, literal)
            if usize::from(*choice) == member::delta_seq::LITERAL.index() =>
        {
            let literal = copy_members(literal, |at, data| {
                if at == member::seq_literal::SEQ_DATA.index() {
                    no_letters(data)
                } else {
                    data.clone()
                }
            });
            Value::Choice(*choice, Box::new(literal))
        }
        other => other.clone(),
    };
    let ext_without_letters = |ext: &Value| match ext {
        Value::Choice(choice, pieces) if usize::from(*choice) == member::seq_ext::DELTA.index() => {
            let pieces = match pieces.as_ref() {
                Value::List(pieces) => {
                    Value::List(pieces.iter().map(literal_without_letters).collect())
                }
                other => other.clone(),
            };
            Value::Choice(*choice, Box::new(pieces))
        }
        other => other.clone(),
    };
    copy_members(bio, |at, inst| {
        if at != member::bioseq::INST.index() {
            return inst.clone();
        }
        copy_members(inst, |at, part| {
            if at == member::seq_inst::SEQ_DATA.index() {
                no_letters(part)
            } else if at == member::seq_inst::EXT.index() {
                ext_without_letters(part)
            } else {
                part.clone()
            }
        })
    })
}

/// Whether any Bioseq or segmented-set master in `root` can query [`TseFeatureIndex`]
/// (feature-derived titles, protein organism-via-CDS suffix adjustment, `ref` descriptor chains,
/// `delta` suffix length walks, or segmented-set master segment handles).
///
/// When `false`, every Bioseq in `root` is a non-`seg`/non-`ref`/non-`map`/non-`delta` Bioseq
/// with no `Seq-inst.ext`, a first `Title` descriptor on the Bioseq itself with a byte other
/// than `.,;~ `, no HTGS-0/1/2 `MolInfo` reconstruction, and (if protein) no `BioSource`
/// descriptor on the Bioseq or any ancestor set, so `generate_defline_core` never calls any
/// `DeflineFeatures` method and `start_entry` has no segmented-set master. The rule is a cheap
/// superset of what the titles read: a title of only `.,;~ ` is kept as it is (NCBI strips
/// those only when another byte is left, as `trim_end_of` does), yet builds the index; and a
/// `segset` builds it even when no Bioseq needs it, which changes no output: `start_entry` reads
/// only a master with a sequence map, and that map comes from the master's `Seq-inst.ext`, which
/// `bioseq_needs_feature_index` counts already. An HTGS-0/1/2 `MolInfo` on a set or on the
/// Bioseq and a protein's `BioSource` on an ancestor set each change a title when skipped (frozen
/// rows `t_d3c5_s1_set_htgs_pooled`, `t_d3c5_s1_bioseq_htgs_titled_pooled`,
/// `t_d3c5_s1_prot_anc_source_cds`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3952-3961
///
/// The walk keeps one cursor over the children of each open `Bioseq-set` (as deep as the sets
/// nest, not as wide as they are): an entry of one Bioseq allocates nothing.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:876-930,3263-3414,3928-4107
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:782-821
fn entry_needs_feature_index(root: &Value, is_set: bool) -> bool {
    // `(children left, whether the set or an ancestor has a source)` of each open set.
    let mut open: Vec<(std::slice::Iter<'_, Value>, bool)> = Vec::new();
    let mut next = Some((root, is_set, false));
    loop {
        let (node, node_is_set, anc_has_source) = match next.take() {
            Some(node) => node,
            None => {
                let Some((children, has_source)) = open.last_mut() else {
                    return false;
                };
                match children.next() {
                    Some(child) => (child, false, *has_source),
                    None => {
                        open.pop();
                        continue;
                    }
                }
            }
        };
        if node_is_set {
            let set_has_source = match set_needs_feature_index(node) {
                SetIndexNeed::Builds => return true,
                SetIndexNeed::Source(source) => anc_has_source || source,
            };
            if let Some(children) = node
                .member(member::bioseq_set::SEQ_SET.index())
                .and_then(as_list)
            {
                open.push((children.iter(), set_has_source));
            }
        } else {
            let Some((choice, inner)) = as_choice(node) else {
                continue;
            };
            if choice == member::seq_entry::SET.index() {
                next = Some((inner, true, anc_has_source));
                continue;
            }
            if choice != member::seq_entry::SEQ.index() {
                continue;
            }
            if bioseq_needs_feature_index(inner, anc_has_source) {
                return true;
            }
        }
    }
}

/// What `entry_needs_feature_index` reads of a `Bioseq-set` (`set_needs_feature_index`).
enum SetIndexNeed {
    /// The set builds the index: a `segset`, or an HTGS-0/1/2 `MolInfo` among its descriptors.
    Builds,
    /// Elsewhere, whether a source is among its descriptors.
    Source(bool),
}

/// What `entry_needs_feature_index` reads of the `Bioseq-set` `set`, its `class` and descriptors.
#[inline]
fn set_needs_feature_index(set: &Value) -> SetIndexNeed {
    const SEGSET: i32 = 2;
    if matches!(
        set.member(member::bioseq_set::CLASS.index()),
        Some(Value::Enum(SEGSET))
    ) {
        return SetIndexNeed::Builds;
    }
    let mut source = false;
    if let Some(descrs) = set
        .member(member::bioseq_set::DESCR.index())
        .and_then(as_list)
    {
        for desc in descrs {
            let Some((c, inner)) = as_choice(desc) else {
                continue;
            };
            if c == member::seqdesc::SOURCE.index() {
                source = true;
            } else if c == member::seqdesc::MOLINFO.index()
                && matches!(
                    inner.member(member::molinfo::TECH.index()),
                    Some(Value::Enum(
                        mol_info::TECH_HTGS_0 | mol_info::TECH_HTGS_1 | mol_info::TECH_HTGS_2
                    ))
                )
            {
                return SetIndexNeed::Builds;
            }
        }
    }
    SetIndexNeed::Source(source)
}

/// Whether one `Bioseq` value can query [`TseFeatureIndex`] (`entry_needs_feature_index`).
pub(crate) fn bioseq_needs_feature_index(bio: &Value, anc_has_source: bool) -> bool {
    let Some(inst) = bio.member(member::bioseq::INST.index()) else {
        return true;
    };
    if inst.member(member::seq_inst::EXT.index()).is_some()
        || matches!(
            inst.member(member::seq_inst::REPR.index()),
            Some(Value::Enum(
                seq_repr::SEG | seq_repr::REF | seq_repr::MAP | seq_repr::DELTA
            ))
        )
    {
        return true;
    }
    let is_aa = matches!(
        inst.member(member::seq_inst::MOL.index()),
        Some(Value::Enum(3))
    );
    if is_aa && anc_has_source {
        return true;
    }
    let mut first_title_nonempty: Option<bool> = None;
    if let Some(descrs) = bio.member(member::bioseq::DESCR.index()).and_then(as_list) {
        for desc in descrs {
            let Some((c, dval)) = as_choice(desc) else {
                continue;
            };
            if c == member::seqdesc::TITLE.index() && first_title_nonempty.is_none() {
                first_title_nonempty = Some(matches!(
                    dval,
                    Value::Str(t) if t.iter().any(|b| !b".,;~ ".contains(b))
                ));
            } else if (c == member::seqdesc::MOLINFO.index()
                && matches!(
                    dval.member(member::molinfo::TECH.index()),
                    Some(Value::Enum(
                        mol_info::TECH_HTGS_0 | mol_info::TECH_HTGS_1 | mol_info::TECH_HTGS_2
                    ))
                ))
                || (is_aa && c == member::seqdesc::SOURCE.index())
            {
                return true;
            }
        }
    }
    first_title_nonempty != Some(true)
}

/// Cold path for entries carrying an `AutodefOptions` descriptor: enables `AutoDefTseData`
/// capture during the single `collect_tree` walk without adding work to non-AutoDef entries.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
#[cold]
#[inline(never)]
fn collect_tree_autodef(
    root: Value,
    is_set: bool,
    skip_unver: bool,
    sets: &mut Vec<SetNode>,
    bioseqs: &mut Vec<BioseqSlot>,
    mut features: Option<&mut TseFeatureIndex>,
) -> Option<usize> {
    if let Some(features) = features.as_deref_mut() {
        features.enable_autodef();
    }
    collect_tree::<true>(root, is_set, skip_unver, sets, bioseqs, features)
}

/// Walks a parsed `Seq-entry` or `Bioseq-set` iteratively (no recursion) to collect all Bioseqs,
/// ancestor descriptor chains, `Unverified` flags, and (when `features` is `Some`) compact TSE
/// defline features.
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:466-496
///
/// Gives the TSE's segmented-set master (`CTSE_Info::GetSegSetMaster`): down the first entries
/// from the top, the Bioseq that is the first entry of the first `segset`, unless that entry is
/// a set.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:782-800
fn collect_tree<const HAS_AUTODEF: bool>(
    root: Value,
    is_set: bool,
    skip_unver: bool,
    sets: &mut Vec<SetNode>,
    bioseqs: &mut Vec<BioseqSlot>,
    mut features: Option<&mut TseFeatureIndex>,
) -> Option<usize> {
    /// Where an entry is on the first entries from the top (`GetSegSetMaster`).
    #[derive(Clone, Copy, PartialEq)]
    enum Chain {
        Off,
        On,
        SegsetFirst,
    }
    enum Work {
        Entry {
            val: Value,
            parent_set: Option<usize>,
            inherited_unver: bool,
            chain: Chain,
        },
        Set {
            val: Value,
            parent_set: Option<usize>,
            inherited_unver: bool,
            chain: Chain,
        },
    }
    // `CBioseq_set::eClass_segset`.
    const SEGSET: i32 = 2;

    let mut segset_master = None;
    let mut stack = vec![if is_set {
        Work::Set {
            val: root,
            parent_set: None,
            inherited_unver: false,
            chain: Chain::On,
        }
    } else {
        Work::Entry {
            val: root,
            parent_set: None,
            inherited_unver: false,
            chain: Chain::On,
        }
    }];

    while let Some(item) = stack.pop() {
        match item {
            Work::Entry {
                mut val,
                parent_set,
                inherited_unver,
                chain,
            } => {
                let Some((choice, inner)) = as_choice_mut(&mut val) else {
                    continue;
                };
                let inner = inner.take();
                if choice == member::seq_entry::SEQ.index() {
                    let mut bio = inner;
                    let ids = extract_bioseq_ids(bio.take_member(member::bioseq::ID.index()));
                    let descr = extract_descr_list(bio.take_member(member::bioseq::DESCR.index()));
                    if let Some(features) = features.as_deref_mut() {
                        if let Some(annot_val) = bio.member(member::bioseq::ANNOT.index()) {
                            features.scan_annots(annot_val);
                            if HAS_AUTODEF {
                                features.scan_autodef_annots(annot_val, Some(bioseqs.len()), None);
                            }
                        }
                    }
                    let own_unver = skip_unver && !inherited_unver && is_unverified_descr(&descr);
                    let inst = bio
                        .take_member(member::bioseq::INST.index())
                        .unwrap_or(Value::Null);
                    let bio_idx = bioseqs.len();
                    if chain == Chain::SegsetFirst {
                        segset_master = Some(bio_idx);
                    }
                    if let Some(features) = features.as_deref_mut() {
                        let inst_len = match inst.member(member::seq_inst::LENGTH.index()) {
                            Some(Value::Int(n)) => Some(*n as u64),
                            _ => None,
                        };
                        features.record_bioseq(bio_idx, inst_len, &inst);
                        if HAS_AUTODEF {
                            let inst_repr = match inst.member(member::seq_inst::REPR.index()) {
                                Some(Value::Enum(r)) => *r,
                                _ => 0,
                            };
                            features.record_autodef_bioseq(
                                bio_idx,
                                parent_set,
                                inst_repr,
                                inst_len.unwrap_or(0),
                            );
                        }
                    }
                    bioseqs.push(BioseqSlot {
                        parent_set,
                        unverified: inherited_unver || own_unver,
                        ids,
                        descr,
                        inst,
                    });
                } else if choice == member::seq_entry::SET.index() {
                    stack.push(Work::Set {
                        val: inner,
                        parent_set,
                        inherited_unver,
                        chain: if chain == Chain::On {
                            Chain::On
                        } else {
                            Chain::Off
                        },
                    });
                }
            }
            Work::Set {
                mut val,
                parent_set,
                inherited_unver,
                chain,
            } => {
                let class = match val.member(member::bioseq_set::CLASS.index()) {
                    Some(Value::Enum(c)) => *c,
                    _ => 0,
                };
                let descr = extract_descr_list(val.take_member(member::bioseq_set::DESCR.index()));
                if let Some(features) = features.as_deref_mut() {
                    if HAS_AUTODEF {
                        features.record_autodef_set(parent_set, class);
                    }
                    if let Some(annot_val) = val.member(member::bioseq_set::ANNOT.index()) {
                        features.scan_annots(annot_val);
                        if HAS_AUTODEF {
                            features.scan_autodef_annots(annot_val, None, Some(sets.len()));
                        }
                    }
                }
                // `CBioseq_set::eClass_nuc_prot` (1): Unverified on a nuc-prot set marks all
                // Bioseqs beneath it (makeblastdb.cpp:474-480).
                let nuc_prot_unver =
                    skip_unver && !inherited_unver && class == 1 && is_unverified_descr(&descr);
                let set_idx = sets.len();
                sets.push(SetNode {
                    parent: parent_set,
                    descr,
                });
                let first_chain = match chain {
                    Chain::On if class == SEGSET => Chain::SegsetFirst,
                    Chain::On => Chain::On,
                    _ => Chain::Off,
                };
                if let Some(children) =
                    take_list(val.take_member(member::bioseq_set::SEQ_SET.index()))
                {
                    for (i, child) in children.into_iter().enumerate().rev() {
                        stack.push(Work::Entry {
                            val: child,
                            parent_set: Some(set_idx),
                            inherited_unver: inherited_unver || nuc_prot_unver,
                            chain: if i == 0 { first_chain } else { Chain::Off },
                        });
                    }
                }
            }
        }
    }
    segset_master
}

/// How LOSAT's refusals of the object manager's step, and of an element stated as NULL that
/// makeblastdb reads, name an object of the ASN.1 input (`annot_index::Refusal::text`).
pub(crate) const ASN_OBJECT: Subject = Subject {
    annot: "an ASN.1 input object whose annot",
    entry: "an ASN.1 input object",
    null_lists: "NCBI's makeblastdb reads as it takes the object and makes its titles (a member of a \
         Bioseq-set, a descriptor of a Bioseq or of a Bioseq-set, a Seq-id of a Bioseq, an \
         annotation, a feature, an alignment or a graph, an annotation's id or desc, the parts of a \
         location, a feature's ids or xref, a Seq-table column, a list inside an alignment, the parts \
         of a Delta-ext, a Blast-def-line-set or its Seq-ids)",
};

/// LOSAT's refusal `refusal` of an object of the ASN.1 input.
fn refused(refusal: Refusal) -> WriteDbError {
    WriteDbError::Unsupported(format!(
        "{} is not supported by LOSAT's makeblastdb",
        refusal.text(ASN_OBJECT)
    ))
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiobj.cpp:1002-1014
/// The end at an element stated as NULL that makeblastdb dereferences through its reference
/// (`CCoreException::eNullPtr`): a report of memory addresses, which LOSAT refuses
/// (`Refusal::NullElement`), or, after the main thread's diagnostic stream failed (`muted`), its
/// line feed with the volumes written so far kept (`annot_index::End::NullPointer`; probe D3c-6a
/// y02, y04, y05, y06, y10, review r03, r05). The one end of every such element of the ASN.1
/// input: the object's walks, its join to the scope, its titles, its Delta-ext and the
/// definition lines of a binary header (`build_db`).
pub(crate) fn null_pointer(muted: bool) -> WriteDbError {
    if muted {
        WriteDbError::Native(End::NullPointer.native())
    } else {
        refused(Refusal::NullElement)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:466-496
/// The end of `CSeqEntrySource`'s constructor with `object` (a Bioseq-set when `is_set`, else a
/// Seq-entry): the walks for `Unverified` and `Parentize`, then the object manager's step as the
/// object joins the scope (`AddTopLevelSeqEntry`), both in `annot_index::index_object`,
/// whose posts go to `warn` at this place and whose last may leave the main thread's diagnostic
/// stream failed for the rest of the run (`set_main_diag_failbit`). Its exception ends the run as
/// NCBI's does, the volumes written so far kept (`WriteDbError::Exception`, `WriteDbError::Std`,
/// `WriteDbError::Native`, the failed write's end among them, exit status 6 where NCBI's is 0);
/// what LOSAT refuses is
/// `WriteDbError::Unsupported`, which leaves no volume (`makeblastdb::is_losat_error`).
///
/// The posts up to phase I are written here; those of phase I and its end wait in the `PhaseI`
/// returned, which `SeqEntrySource::from_root` finishes after the segmented-set master's posts
/// (`TseFeatureIndex::start_entry`), as NCBI builds `CMasterSeqSegments` between the attach and
/// phase I (`Indexed::phase_i`). A run that ends before phase I ends here.
fn join_scope(object: V<'_>, is_set: bool, warn: Warn<'_>) -> Result<PhaseI, WriteDbError> {
    let muted = main_diag_failbit();
    let indexed = annot_index::index_object(object, is_set, muted).map_err(refused)?;
    let mut posts = indexed.posts;
    let (at, muted_at_phase_i) = indexed.phase_i.unwrap_or((posts.len(), indexed.muted));
    let phase_i_posts = posts.split_off(at);
    let mut end = indexed.end;
    PhaseI {
        posts,
        muted: muted_at_phase_i,
        end: if indexed.phase_i.is_none() {
            end.take()
        } else {
            None
        },
    }
    .finish(warn)?;
    Ok(PhaseI {
        posts: phase_i_posts,
        muted: indexed.muted,
        end,
    })
}

/// Posts of the object manager's step with the stream's state after them and the end of the run
/// they lead to, written by `finish` (`join_scope`).
struct PhaseI {
    posts: Posts,
    muted: bool,
    end: Option<End>,
}

impl PhaseI {
    /// Writes the posts, leaves the stream failed where they did, and ends the run where the step
    /// does: its exception as NCBI's (`join_scope`).
    fn finish(self, warn: Warn<'_>) -> Result<(), WriteDbError> {
        let posts = self.posts.text();
        if !posts.is_empty() {
            warn(posts.strip_suffix(b"\n").unwrap_or(&posts));
        }
        if self.muted {
            set_main_diag_failbit();
        }
        match self.end {
            None => Ok(()),
            Some(End::Exception(e)) => Err(WriteDbError::Exception(e)),
            Some(End::Std(what)) => Err(WriteDbError::Std(what.to_string())),
            Some(end) => Err(WriteDbError::Native(end.native())),
        }
    }
}

#[inline(always)]
fn extract_bioseq_ids(val: Option<Value>) -> Vec<ParsedSeqId> {
    let Some(items) = take_list(val) else {
        return Vec::new();
    };
    let mut ids = Vec::with_capacity(items.len());
    // The object manager's step stopped at a Seq-id stated as NULL (`join_scope`).
    for item in items {
        if let Some(id) = item.into_seq_id() {
            ids.push(id);
        }
    }
    ids
}

fn extract_descr_list(val: Option<Value>) -> Vec<Value> {
    // A descriptor stated as NULL stays: makeblastdb reads it when it makes the title
    // (`generate_asn_title`), or, before the first `Unverified` user object, in its walks
    // (`objmgr::annot_index::index_object`).
    take_list(val).unwrap_or_default()
}

/// `CSeqEntrySource::IsUnverified`: whether `descr` holds a `User-object` whose `type` is a
/// string matching `"Unverified"` without ASCII case.
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:413-435
fn is_unverified_descr(descr: &[Value]) -> bool {
    descr.iter().any(|desc| {
        as_choice(desc)
            .filter(|(c, _)| *c == member::seqdesc::USER.index())
            .and_then(|(_, inner)| inner.member(member::user_object::TYPE.index()))
            .and_then(object_id_str)
            .is_some_and(|name| name.eq_ignore_ascii_case(b"Unverified"))
    })
}

/// Populates `features.id_to_bioseq` (and `features.interner` for `Giim` handles) from all Bioseqs
/// of the entry after `join_scope` has already checked duplicate Seq-ids (`x_SetBioseqIds`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:891-906
fn populate_bioseq_ids(bioseqs: &[BioseqSlot], features: &mut TseFeatureIndex) {
    for (b_idx, slot) in bioseqs.iter().enumerate() {
        for id in &slot.ids {
            let hkey = match mask_handle_key(id) {
                Ok(Some(key)) => HandleKey::Bytes(key),
                Ok(None) => continue,
                Err(TreeHandle::Giim { id: num }) => {
                    let ParsedSeqId::Giim(g) = id else {
                        unreachable!("TreeHandle::Giim only comes from ParsedSeqId::Giim");
                    };
                    let (h, _) = features.interner.giim_find_or_create(g, num);
                    HandleKey::Giim(num, h)
                }
            };
            features.id_to_bioseq.insert(hkey, b_idx);
        }
    }
}
/// `CUnassignedMember::eGet` at `src/serial/serialobject.cpp:306` (`object_frame::UNASSIGNED_MEMBER`).
fn unassigned_member(message: &str) -> NcbiException {
    NcbiException::new(UNASSIGNED_MEMBER, message)
}

/// `CSeq_inst::GetLength` of a Bioseq whose `Seq-inst.length` is omitted (`x_SetFlags`, or
/// `AddSequences` for `AsnBioseq::unset_length`).
pub(crate) fn unset_inst_length() -> WriteDbError {
    WriteDbError::Exception(unassigned_member(
        "CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length",
    ))
}

fn object_id_str(val: &Value) -> Option<&[u8]> {
    match as_choice(val) {
        Some((choice, Value::Str(bytes))) if choice == member::object_id::STR.index() => {
            Some(bytes)
        }
        _ => None,
    }
}

fn object_id_int(val: &Value) -> Option<i64> {
    match as_choice(val) {
        Some((choice, Value::Int(n))) if choice == member::object_id::ID.index() => Some(*n),
        _ => None,
    }
}

/// `COrg_ref::GetTaxId`: the first `taxon` dbtag whose tag is an integer (`id`), else 0.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Org_ref.cpp:71-90
fn org_taxids(org: &Value) -> impl Iterator<Item = i32> + '_ {
    let tags = org
        .member(member::org_ref::DB.index())
        .and_then(as_list)
        .unwrap_or(&[]);
    tags.iter().filter_map(move |tag| {
        if !matches!(tag.member(member::dbtag::DB.index()), Some(Value::Str(db)) if db.as_slice() == b"taxon") {
            return None;
        }
        object_id_int(tag.member(member::dbtag::TAG.index())?).map(|id| id as i32)
    })
}

/// Single pass over one Bioseq's `Seq-descr` list extracting:
/// - `x_GetBioseqBinaryHeader` (`ASN1_BlastDefLine` user object),
/// - `CFastaReader` `DefLine` string (last matching user object),
/// - all `taxon` dbtag integer IDs (`x_BuildDeflinesFromBioseq`), plus `s_GetTaxId` when the
///   Bioseq's own `CBioseq::GetTaxId` is zero.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/Bioseq.cpp:177-199
/// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:367-389,534-541
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:441-489,608-640,1737-1765
fn scan_bioseq_slot_descrs(
    descr: &[Value],
    ancestors: &[&[Value]],
) -> (Option<Vec<u8>>, Option<Vec<u8>>, Vec<i32>) {
    const BIN_HDR_LABEL: &[u8] = b"ASN1_BlastDefLine";
    let mut from_source = 0i32;
    let mut from_org = 0i32;
    let mut first_own_taxid: Option<i32> = None;
    let mut descr_taxids = Vec::new();
    let mut binary_header = None;
    let mut bin_hdr_done = false;
    let mut cfastareader_defline = None;

    for desc in descr {
        let Value::Choice(c, inner) = desc else {
            continue;
        };
        let choice = usize::from(*c);
        if choice == member::seqdesc::ORG.index() {
            let start = descr_taxids.len();
            descr_taxids.extend(org_taxids(inner));
            let first = descr_taxids.get(start).copied().unwrap_or(0);
            first_own_taxid.get_or_insert(first);
            if from_source == 0 {
                from_org = first;
            }
        } else if choice == member::seqdesc::SOURCE.index() {
            let first = if let Some(org) = inner.member(member::biosource::ORG.index()) {
                let start = descr_taxids.len();
                descr_taxids.extend(org_taxids(org));
                let t = descr_taxids.get(start).copied().unwrap_or(0);
                if from_source == 0 {
                    from_source = t;
                }
                t
            } else {
                0
            };
            first_own_taxid.get_or_insert(first);
        } else if choice == member::seqdesc::USER.index() {
            let Some(ty) = inner
                .member(member::user_object::TYPE.index())
                .and_then(object_id_str)
            else {
                continue;
            };
            if !bin_hdr_done && ty == BIN_HDR_LABEL {
                if let Some(octets) = parse_binary_header_user(inner, BIN_HDR_LABEL) {
                    bin_hdr_done = true;
                    binary_header = octets;
                }
            } else if ty == b"CFastaReader" {
                if let Some(defline) = parse_cfastareader_defline_user(inner) {
                    cfastareader_defline = Some(defline);
                }
            }
        }
    }

    let own_taxid = if from_source != 0 {
        from_source
    } else {
        from_org
    };
    if own_taxid == 0 {
        let inherited = match first_own_taxid {
            Some(t) => t,
            None => ancestor_first_taxid(ancestors),
        };
        if inherited != 0 {
            descr_taxids.push(inherited);
        }
    }

    (binary_header, cfastareader_defline, descr_taxids)
}

/// Parses an `ASN1_BlastDefLine` user object for `x_GetBioseqBinaryHeader`.
/// Returns `Some(octets)` when the first field is labeled `ASN1_BlastDefLine` with
/// `data.oss` (terminating further search even if `octets` is `None`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:441-489
#[cold]
fn parse_binary_header_user(obj: &Value, label: &[u8]) -> Option<Option<Vec<u8>>> {
    let first = obj
        .member(member::user_object::DATA.index())
        .and_then(as_list)
        .and_then(|f| f.first())?;
    if first
        .member(member::user_field::LABEL.index())
        .and_then(object_id_str)
        != Some(label)
    {
        return None;
    }
    let (fchoice, data) = first
        .member(member::user_field::DATA.index())
        .and_then(as_choice)?;
    if fchoice != member::user_field::data::OSS.index() {
        return None;
    }
    let octets = match as_list(data).and_then(|oss| oss.first()) {
        Some(Value::Octets(bytes)) if !bytes.is_empty() => Some(bytes.clone()),
        _ => None,
    };
    Some(octets)
}

/// Extracts the first `DefLine` string field from a `CFastaReader` user object.
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:1737-1765
#[cold]
fn parse_cfastareader_defline_user(obj: &Value) -> Option<Vec<u8>> {
    let fields = obj
        .member(member::user_object::DATA.index())
        .and_then(as_list)?;
    for field in fields {
        if field
            .member(member::user_field::LABEL.index())
            .and_then(object_id_str)
            != Some(b"DefLine")
        {
            continue;
        }
        if let Some((fchoice, Value::Str(text))) = field
            .member(member::user_field::DATA.index())
            .and_then(as_choice)
        {
            if fchoice == member::user_field::data::STR.index() {
                return Some(text.clone());
            }
        }
    }
    None
}

/// Walks ancestor `Bioseq-set` descriptors upward, returning the `GetTaxId()` of the very first
/// `source` or `org` descriptor found (even if 0).
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:367-389
fn ancestor_first_taxid(ancestors: &[&[Value]]) -> i32 {
    for level in ancestors {
        for (tag, inner) in level.iter().filter_map(as_choice) {
            if tag == member::seqdesc::SOURCE.index() {
                return inner
                    .member(member::biosource::ORG.index())
                    .and_then(|org| org_taxids(org).next())
                    .unwrap_or(0);
            }
            if tag == member::seqdesc::ORG.index() {
                return org_taxids(inner).next().unwrap_or(0);
            }
        }
    }
    0
}

/// Extracts the non-local Seq-id paired with a local Bioseq ID in `Seq-hist.assembly`
/// (`CBioseq::GetNonLocalId` fallback for `s_UseFastaReaderDeflines`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/Bioseq.cpp:292-325
fn extract_hist_old_id(hist: &Value, bio_ids: &[ParsedSeqId]) -> Option<ParsedSeqId> {
    let best_local = find_best(bio_ids, best_non_local_rank)?;
    if !matches!(best_local, ParsedSeqId::Local(_)) {
        return None;
    }
    let aligns = hist
        .member(member::seq_hist::ASSEMBLY.index())
        .and_then(as_list)?;
    for align in aligns {
        let Some((choice, seg)) = align
            .member(member::seq_align::SEGS.index())
            .and_then(as_choice)
        else {
            continue;
        };
        if choice != member::seq_align::segs::DENSEG.index() {
            continue;
        }
        let dim = match seg.member(member::dense_seg::DIM.index()) {
            Some(Value::Int(d)) => *d,
            None => 2,
            _ => continue,
        };
        if dim != 2 {
            continue;
        }
        let Some(ids) = seg.member(member::dense_seg::IDS.index()).and_then(as_list) else {
            continue;
        };
        if ids.len() != 2 {
            continue;
        }
        let (Value::SeqId(id1), Value::SeqId(id2)) = (&ids[0], &ids[1]) else {
            continue;
        };
        let eq_local = |a: &ParsedSeqId| {
            matches!(a, ParsedSeqId::Local(_))
                && mask_handle_key(a).ok().flatten() == mask_handle_key(best_local).ok().flatten()
        };
        if eq_local(id1) && !matches!(id2.as_ref(), ParsedSeqId::Local(_)) {
            return Some((**id2).clone());
        }
        if eq_local(id2) && !matches!(id1.as_ref(), ParsedSeqId::Local(_)) {
            return Some((**id1).clone());
        }
    }
    None
}

/// Moves `Seq-data` bytes out of a parsed `Value` without copying.
fn value_to_seq_data(mut val: Value) -> SeqData {
    let Some((idx, inner)) = as_choice_mut(&mut val) else {
        return SeqData::Other;
    };
    if idx == member::seq_data::IUPACNA.index() {
        return take_str(inner).map_or(SeqData::Other, SeqData::Iupacna);
    }
    if idx == member::seq_data::IUPACAA.index() {
        return take_str(inner).map_or(SeqData::Other, SeqData::Iupacaa);
    }
    if idx == member::seq_data::NCBI2NA.index() {
        return take_octets(inner).map_or(SeqData::Other, SeqData::Ncbi2na);
    }
    if idx == member::seq_data::NCBI4NA.index() {
        return take_octets(inner).map_or(SeqData::Other, SeqData::Ncbi4na);
    }
    if idx == member::seq_data::NCBIEAA.index() {
        return take_str(inner).map_or(SeqData::Other, SeqData::Ncbieaa);
    }
    if idx == member::seq_data::NCBISTDAA.index() {
        return take_octets(inner).map_or(SeqData::Other, SeqData::Ncbistdaa);
    }
    SeqData::Other
}

/// Extracts `Delta-ext` items from `Seq-inst.ext`, moving literal byte buffers out of `Value`.
fn extract_delta_ext(mut ext: Value) -> Option<Vec<AsnDeltaItem>> {
    let (choice, inner) = as_choice_mut(&mut ext)?;
    if choice != member::seq_ext::DELTA.index() {
        return None;
    }
    let items = take_list(Some(inner.take()))?;
    let mut out = Vec::with_capacity(items.len());
    for mut item in items {
        if matches!(item, Value::Null) {
            out.push(AsnDeltaItem::NullElement);
            continue;
        }
        let Some((dchoice, dval)) = as_choice_mut(&mut item) else {
            continue;
        };
        if dchoice == member::delta_seq::LOC.index() {
            let is_null =
                matches!(as_choice(dval), Some((lc, _)) if lc == member::seq_loc::NULL.index());
            out.push(if is_null {
                AsnDeltaItem::LocNull
            } else {
                AsnDeltaItem::LocOther
            });
        } else if dchoice == member::delta_seq::LITERAL.index() {
            let mut lit = dval.take();
            let length = match lit.member(member::seq_literal::LENGTH.index()) {
                Some(Value::Int(n)) => Some(*n as u32),
                _ => None,
            };
            let entry = match lit.take_member(member::seq_literal::SEQ_DATA.index()) {
                None => AsnDeltaItem::LiteralNoData(length),
                Some(mut data) => match as_choice_mut(&mut data) {
                    Some((c, v)) if c == member::seq_data::NCBI2NA.index() => {
                        match take_octets(v) {
                            Some(bytes) => AsnDeltaItem::LiteralNcbi2na { length, bytes },
                            None => AsnDeltaItem::LiteralUnhandled,
                        }
                    }
                    Some((c, v)) if c == member::seq_data::NCBI4NA.index() => {
                        match take_octets(v) {
                            Some(bytes) => AsnDeltaItem::LiteralNcbi4na { length, bytes },
                            None => AsnDeltaItem::LiteralUnhandled,
                        }
                    }
                    Some((c, _)) if c == member::seq_data::GAP.index() => {
                        AsnDeltaItem::LiteralGap { length }
                    }
                    _ => AsnDeltaItem::LiteralUnhandled,
                },
            };
            out.push(entry);
        }
    }
    Some(out)
}

/// `s_FixBioseqDeltas` for an ASN.1 `Bioseq`: expands a nucleotide literal-only delta sequence
/// directly into packed NCBI4na bytes (`Ncbi4naBuilder`), matching every NCBI throw site and
/// wrapping the resulting length to 32 bits.
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:290-415
pub(crate) fn fix_asn_delta(bioseq: &mut AsnBioseq) -> Result<(), WriteDbError> {
    if bioseq.seq_data.is_some() {
        return Ok(());
    }
    let Some(items) = bioseq.delta.take() else {
        return Ok(());
    };
    const fn delta_site(line: u32) -> ThrowSite {
        ThrowSite {
            file: "src/objtools/blast/seqdb_writer/build_db.cpp",
            line,
            kind: "CMultisourceException::eArgErr",
            function: Some("BLASTDB::ncbi::s_FixBioseqDeltas"),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:297-304
    if !bioseq.is_na {
        let mut best = Vec::new();
        if let Some(id) = find_best(&bioseq.ids, best_rank_score) {
            label::fasta(id, &mut best);
        }
        return Err(ncbi_err(
            delta_site(303),
            [
                best.as_slice(),
                b": Protein delta sequences are not supported.",
            ]
            .concat(),
        ));
    }

    let Some(first) = items.first() else {
        return Err(WriteDbError::Unsupported(
            "an empty Delta-ext list (NCBI makeblastdb dereferences an empty list there)"
                .to_string(),
        ));
    };
    if matches!(first, AsnDeltaItem::LocNull | AsnDeltaItem::LocOther) {
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:309-310
        return Ok(());
    }

    // Validate items in NCBI's exact iteration order and compute total letter count before
    // reserving the single NCBI4na output buffer (avoiding reallocation and handling OOM cleanly).
    let mut total_letters = 0usize;
    for item in &items {
        let add = match item {
            // A NULL element: `CRef`'s dereference (probe r03b: an address report; r03: after
            // the stream failed, its line feed).
            AsnDeltaItem::NullElement => return Err(null_pointer(main_diag_failbit())),
            AsnDeltaItem::LocNull => 1usize,
            AsnDeltaItem::LocOther => {
                return Err(ncbi_err(
                    delta_site(409),
                    "Bioseq must have Seq-data or Delta containing only literals.",
                ));
            }
            AsnDeltaItem::LiteralNoData(Some(len)) => *len as usize,
            AsnDeltaItem::LiteralNoData(None) => {
                return Err(ncbi_err(
                    delta_site(338),
                    "Part of the delta sequence, including its length, is un-available.",
                ));
            }
            AsnDeltaItem::LiteralNcbi2na { length, bytes } => {
                require_literal_len(*length)?.min(bytes.len().saturating_mul(4))
            }
            AsnDeltaItem::LiteralNcbi4na { length, bytes } => {
                require_literal_len(*length)?.min(bytes.len().saturating_mul(2))
            }
            AsnDeltaItem::LiteralGap { length } => require_literal_len(*length)?,
            AsnDeltaItem::LiteralUnhandled => {
                return Err(ncbi_err(
                    delta_site(360),
                    "Unhandled type of sequence data encountered.",
                ));
            }
        };
        total_letters = total_letters
            .checked_add(add)
            .ok_or(WriteDbError::OutOfMemory)?;
    }

    let mut builder =
        Ncbi4naBuilder::with_letters(total_letters).map_err(|_| WriteDbError::OutOfMemory)?;
    for item in items {
        match item {
            AsnDeltaItem::LocNull => builder.push_run(0x0f, 1),
            AsnDeltaItem::LiteralNoData(Some(len))
            | AsnDeltaItem::LiteralGap { length: Some(len) } => {
                builder.push_run(0x0f, len as usize);
            }
            AsnDeltaItem::LiteralNcbi2na {
                length: Some(len),
                bytes,
            } => builder.push_ncbi2na(&bytes, len as usize),
            AsnDeltaItem::LiteralNcbi4na {
                length: Some(len),
                bytes,
            } => builder.push_ncbi4na(&bytes, 0, len as usize),
            _ => {}
        }
    }
    let letters = builder.letters() as u32;
    bioseq.seq_data = Some(SeqData::Ncbi4na(builder.into_bytes()));
    bioseq.length = u64::from(letters);
    Ok(())
}

#[cfg(test)]
#[path = "asn_source_tests.rs"]
mod tests;
