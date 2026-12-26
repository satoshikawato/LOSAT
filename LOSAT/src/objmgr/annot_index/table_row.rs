//! The feature that NCBI's object manager makes of a row of a feature Seq-table
//! (`CSeqTableInfo::UpdateSeq_feat`): its location and product, `partial`, then each column that
//! sets a field, in the table's order. The columns are those of `TableInfo`, their values those of
//! `Caches`; the feature is the generic value of a Seq-feat, as a reader of a feature table has it.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/seq_table_info.cpp:145-335, 606-697, 1009-1048
//! NCBI reference (598d8ae6): c++/src/objmgr/seq_table_setters.cpp:56-560

use std::sync::Arc;

use super::range::LiveHandles;
use super::table::{Caches, Column, FuzzEnd, LocColumns, Setter, TableInfo, Want};
use super::view::V;
use super::{Refusal, Stop};
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::serial::asn_types::{
    members, resolved,
    table::{member, named},
    type_info, Kind, Storage, Value, M,
};
use crate::seqid::ParsedSeqId;

/// A good feature table (`is_good_feat_table`), whose rows are made into features one at a time.
pub(crate) struct FeatTable<'a> {
    info: TableInfo<'a>,
    caches: Caches,
    setters: Vec<(Set<'a>, Column<'a>)>,
}

/// The feature of a row.
#[derive(Debug)]
pub(crate) struct Row {
    /// The Seq-feat. Without `end` it has every field that NCBI sets; `data` is absent where
    /// NCBI's has no variant. With `end` it has at most the location, the product and `partial`.
    pub(crate) feat: Value,
    /// NCBI's "Bad field data type" posts, each time it makes the row.
    pub(crate) posts: Vec<BadType>,
    /// Why there is no feature.
    pub(crate) end: Option<RowEnd>,
}

/// NCBI's post of a column whose data no setter takes: `(1213.<code>) Bad field data type:
/// <which>`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BadType {
    pub(crate) code: u32,
    /// `Which()` of the column's data.
    pub(crate) which: u32,
}

/// What ends the making of a row.
#[derive(Debug)]
pub(crate) enum RowEnd {
    /// NCBI's exception.
    Exception(NcbiException),
    /// NCBI's `std::exception` and its `what()`.
    Std(&'static str),
    /// LOSAT's refusal.
    Refuse(RowRefusal),
}

/// A row that LOSAT does not make, where NCBI makes one (all but `Index`): the column's name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum RowRefusal {
    /// A value that the table's index refuses too.
    Index(Refusal),
    /// The column sets a field inside `location` or `product`: NCBI has indexed the row by its
    /// location columns, and writes into the table's own Seq-loc or Seq-id, which later rows share.
    /// So does a fuzz column (whose name may be empty) of a Seq-loc column with a default.
    Location(Vec<u8>),
    /// The column sets a field inside a Seq-id, which LOSAT keeps as its own model.
    SeqId(Vec<u8>),
    /// The column leaves a CHOICE other than `data` without a variant, which a value cannot hold.
    NoVariant(Vec<u8>),
}

impl From<Stop> for RowEnd {
    fn from(stop: Stop) -> RowEnd {
        match stop {
            Stop::Exception(e) => RowEnd::Exception(e),
            Stop::Std(what) => RowEnd::Std(what),
            Stop::NullPointer(refusal) | Stop::Refuse(refusal) => {
                RowEnd::Refuse(RowRefusal::Index(refusal))
            }
            Stop::FailedWrite => unreachable!("the columns' values write nothing"),
        }
    }
}

impl<'a> FeatTable<'a> {
    /// The Seq-table `table`, `None` unless it is a good feature table. Its columns' messages are
    /// those of the index (`Indexer::table_info`), written when the entry joined the scope.
    pub(crate) fn of(table: V<'a>) -> Result<Option<Self>, RowEnd> {
        let mut caches = Caches::default();
        let mut handles = LiveHandles::default();
        let info = TableInfo::of(table, &mut caches, &mut handles, &mut Vec::new())?;
        if !info.is_feat {
            return Ok(None);
        }
        let setters = info
            .setters
            .iter()
            .filter_map(|&(setter, column)| Some((Set::of(setter, column)?, column)))
            .collect();
        Ok(Some(FeatTable {
            info,
            caches,
            setters,
        }))
    }

    /// Whether NCBI keeps the table as one object ("Sorted, max length").
    pub(crate) fn sorted(&self) -> bool {
        self.info.sorted
    }

    /// The number of rows.
    pub(crate) fn rows(&self) -> u64 {
        self.info.num_rows.max(0) as u64
    }

    /// Whether the row has no feature (`RowIsDisabled`).
    pub(crate) fn is_disabled(&mut self, row: u64) -> Result<bool, RowEnd> {
        Ok(self.info.row_is_disabled(&mut self.caches, row)?)
    }

    /// The feature of `row` (`UpdateSeq_feat`).
    pub(crate) fn feature(&mut self, row: u64) -> Row {
        let mut made = Row {
            feat: Value::Sequence(Vec::new()),
            posts: Vec::new(),
            end: None,
        };
        if let Err(end) = self.update(row, &mut made) {
            if let Value::Sequence(set) = &mut made.feat {
                use member::seq_feat::{LOCATION, PARTIAL, PRODUCT};
                set.retain(|(at, _)| [LOCATION.at, PRODUCT.at, PARTIAL.at].contains(at));
            }
            made.end = Some(end);
        }
        made
    }

    fn update(&mut self, row: u64, made: &mut Row) -> Result<(), RowEnd> {
        use member::seq_feat::{LOCATION, PARTIAL, PRODUCT};
        let FeatTable {
            info,
            caches,
            setters,
        } = self;
        for (cols, m) in [(&info.loc, LOCATION), (&info.product, PRODUCT)] {
            if cols.is_set {
                let mut loc = location(caches, cols, row)?;
                let fuzz = set_fuzz(caches, cols, row, &mut loc, &mut made.posts);
                made.feat.set_member(m.index(), loc);
                fuzz?;
            }
        }
        if let Some(partial) = info.partial {
            if let Some(value) = caches.column_try_get(partial, row, Want::Bool)? {
                made.feat
                    .set_member(PARTIAL.index(), Value::Bool(value != 0));
            }
        }
        for (set, column) in setters {
            match cell(caches, *column, row, Target::Feature)? {
                Found::Value(cell) => set.apply(&mut made.feat, cell)?,
                Found::Bad(bad) => made.posts.push(bad),
                Found::Nothing => {}
            }
        }
        Ok(())
    }
}

/// The location of `row` without its fuzz (`CSeqTableLocColumns::UpdateSeq_loc`).
fn location(caches: &mut Caches, cols: &LocColumns<'_>, row: u64) -> Result<Value, Stop> {
    use member::{seq_interval, seq_loc, seq_point};
    if let Some(column) = cols.loc {
        return match caches.column_seq_loc(column, row)? {
            Some(loc) => Ok(loc.value.clone()),
            None => Err(Stop::NullPointer(Refusal::NullPointer)),
        };
    }
    let id = match cols.id {
        Some(column) => caches
            .column_seq_id(column, row)?
            .map(|id| id.value.clone()),
        None => None,
    };
    let id = match id {
        Some(id) => id,
        // The gi stays 0 without a value, also for an id column.
        None => {
            let gi = match cols.gi.filter(|_| cols.id.is_none()) {
                Some(column) => caches.column_try_get(column, row, Want::Int8)?,
                None => None,
            };
            Value::SeqId(Arc::new(ParsedSeqId::Gi(gi.unwrap_or(0))))
        }
    };
    let from = match cols.from {
        Some(column) => caches.column_try_get(column, row, Want::Int4)?,
        None => None,
    };
    let Some(from) = from else {
        return Ok(choice(seq_loc::WHOLE, id));
    };
    let strand = match cols.strand {
        Some(column) => caches.column_try_get(column, row, Want::Int4)?,
        None => None,
    };
    let strand = strand
        .filter(|&strand| strand >= 0)
        .map(|strand| Value::Enum(strand as i32));
    let to = match cols.to {
        Some(column) => caches.column_try_get(column, row, Want::Int4)?,
        None => None,
    };
    // `TSeqPos` of the `int`.
    let position = |value: i64| Some(Value::Int(i64::from(value as i32 as u32)));
    Ok(match to {
        None => choice(
            seq_loc::PNT,
            sequence([
                (seq_point::POINT, position(from)),
                (seq_point::STRAND, strand),
                (seq_point::ID, Some(id)),
            ]),
        ),
        Some(to) => choice(
            seq_loc::INT,
            sequence([
                (seq_interval::FROM, position(from)),
                (seq_interval::TO, position(to)),
                (seq_interval::STRAND, strand),
                (seq_interval::ID, Some(id)),
            ]),
        ),
    })
}

/// The fuzz columns of the location `loc` of `row`.
fn set_fuzz(
    caches: &mut Caches,
    cols: &LocColumns<'_>,
    row: u64,
    loc: &mut Value,
    posts: &mut Vec<BadType>,
) -> Result<(), RowEnd> {
    use member::{int_fuzz, seq_interval, seq_loc, seq_point};
    const PNT: u16 = seq_loc::PNT.at;
    const INT: u16 = seq_loc::INT.at;
    for &(end, column) in &cols.extra {
        let value = match cell(caches, column, row, Target::Location)? {
            Found::Value(Cell::Int(value)) => value,
            Found::Value(cell) => return Err(incompatible(cell, Target::Location)),
            Found::Bad(bad) => {
                posts.push(bad);
                continue;
            }
            Found::Nothing => continue,
        };
        let Value::Choice(variant, part) = &mut *loc else {
            unreachable!("a Seq-loc is a CHOICE");
        };
        let m = match (end, *variant) {
            (FuzzEnd::From, PNT) => seq_point::FUZZ,
            (FuzzEnd::From, INT) => seq_interval::FUZZ_FROM,
            (FuzzEnd::To, INT) => seq_interval::FUZZ_TO,
            _ => {
                let (line, function) = match end {
                    FuzzEnd::From => (153, "ncbi::objects::CSeqTableSetLocFuzzFromLim::SetInt"),
                    FuzzEnd::To => (165, "ncbi::objects::CSeqTableSetLocFuzzToLim::SetInt"),
                };
                return Err(setter_throw(line, function, "Incompatible fuzz field"));
            }
        };
        // The Seq-loc is the table's own: rows that share one share its fuzz.
        if cols
            .loc
            .is_some_and(|loc| loc.default().is_some() || loc.sparse_other().is_some())
        {
            let name = column.field_name().unwrap_or_default();
            return Err(RowEnd::Refuse(RowRefusal::Location(name.to_vec())));
        }
        part.set_member(m.index(), choice(int_fuzz::LIM, Value::Enum(value)));
    }
    Ok(())
}

/// A value that a column gives a setter: `SetInt`, `SetInt8`, `SetReal`, `SetString`, `SetBytes`.
#[derive(Clone, Copy, Debug)]
enum Cell<'a> {
    Int(i32),
    Int8(i64),
    Real(f64),
    Str(&'a [u8]),
    Bytes(&'a [u8]),
}

/// What a column has for a row.
enum Found<'a> {
    Value(Cell<'a>),
    /// Data that no setter takes, which counts as a value.
    Bad(BadType),
    Nothing,
}

/// The setters a value is for: of a Seq-loc or of a Seq-feat.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Target {
    Location,
    Feature,
}

/// The value of `column` for `row` (`CSeqTableColumnInfo::UpdateSeq_loc`, `UpdateSeq_feat`).
fn cell<'a>(
    caches: &mut Caches,
    column: Column<'a>,
    row: u64,
    target: Target,
) -> Result<Found<'a>, Stop> {
    let mut index = row;
    if let Some(sparse) = column.sparse() {
        match caches.sparse_index_at(sparse, row)? {
            Some(at) => index = at,
            None => {
                return Ok(match column.sparse_other() {
                    Some(other) => single_cell(other, target),
                    None => Found::Nothing,
                })
            }
        }
    }
    if let Some(data) = column.data() {
        let found = multi_cell(caches, data, index, target)?;
        if !matches!(found, Found::Nothing) {
            return Ok(found);
        }
    }
    Ok(match column.default() {
        Some(default) => single_cell(default, target),
        // A column of a header alone touches the field.
        None if column.data().is_none() => Found::Value(Cell::Int(0)),
        None => Found::Nothing,
    })
}

/// The value of a `SeqTable-single-data`.
fn single_cell(single: V<'_>, target: Target) -> Found<'_> {
    let (variant, value) = single.choice();
    Found::Value(match (variant, target) {
        ("int", _) => Cell::Int(value.int() as i32),
        ("int8", _) => Cell::Int8(value.int()),
        ("real", _) => Cell::Real(value.real()),
        ("string", _) => Cell::Str(value.str()),
        ("bytes", Target::Feature) => Cell::Bytes(value.octets()),
        ("bit", Target::Feature) => Cell::Int(i32::from(matches!(value.value, Value::Bool(true)))),
        _ => {
            return bad_type(
                single,
                match target {
                    Target::Location => 1,
                    Target::Feature => 2,
                },
            )
        }
    })
}

/// The value at `index` of a `SeqTable-multi-data`, by the type of its values (`GetValueType`).
fn multi_cell<'a>(
    caches: &mut Caches,
    data: V<'a>,
    index: u64,
    target: Target,
) -> Result<Found<'a>, Stop> {
    let mut of = data;
    let (variant, value) = loop {
        match of.choice() {
            ("int-delta", deltas) => of = deltas,
            other => break other,
        }
    };
    let at = usize::try_from(index).ok();
    let delta = of.value as *const Value != data.value as *const Value;
    let found = match (variant, target) {
        ("int" | "int1" | "int2", _) => caches
            .multi_try_get(data, index, Want::Int4)?
            .map(|value| Cell::Int(value as i32)),
        ("int-scaled", _) if caches.int_size(of) <= 4 => caches
            .multi_try_get(data, index, Want::Int4)?
            .map(|value| Cell::Int(value as i32)),
        ("int8" | "int-scaled", _) => caches
            .multi_try_get(data, index, Want::Int8)?
            .map(Cell::Int8),
        // The sums of an `int-delta` of reals read its first delta as an integer, which throws.
        ("real", _) if delta => caches
            .multi_try_get(data, index, Want::Int8)?
            .map(|value| Cell::Real(value as f64)),
        ("real", _) => match value.value {
            Value::Reals(reals) => at.and_then(|at| reals.get(at)).copied().map(Cell::Real),
            _ => None,
        },
        ("string" | "common-string", _) if delta => {
            return Err(no_pointer(611, "GetStringPtr", "string"))
        }
        ("bytes" | "common-bytes", Target::Feature) if delta => {
            return Err(no_pointer(691, "GetBytesPtr", "OCTET STRING"))
        }
        ("string", _) => at.and_then(|at| value.item(at)).map(|s| Cell::Str(s.str())),
        ("bytes", Target::Feature) => at
            .and_then(|at| value.item(at))
            .map(|bytes| Cell::Bytes(bytes.octets())),
        ("common-string", _) => {
            use member::commonstring_table::{INDEXES, STRINGS};
            common(value, INDEXES, STRINGS, at).map(|s| Cell::Str(s.str()))
        }
        ("common-bytes", Target::Feature) => {
            use member::commonbytes_table::{BYTES, INDEXES};
            common(value, INDEXES, BYTES, at).map(|bytes| Cell::Bytes(bytes.octets()))
        }
        _ => {
            return Ok(bad_type(
                data,
                match target {
                    Target::Location => 4,
                    Target::Feature => 7,
                },
            ))
        }
    };
    Ok(found.map_or(Found::Nothing, Found::Value))
}

/// The element of `values` that the index at `at` of a common table names, if there is one.
fn common<'a>(table: V<'a>, indexes: M, values: M, at: Option<usize>) -> Option<V<'a>> {
    let index = table.field(indexes).int_at(at?)?;
    table.field(values).item(usize::try_from(index).ok()?)
}

/// The post of `data`, whose `Which()` counts its variants from 1.
fn bad_type(data: V<'_>, code: u32) -> Found<'_> {
    Found::Bad(BadType {
        code,
        which: u32::from(data.choice_index().0) + 1,
    })
}

/// A column's setter with what it reads of the column's name.
enum Set<'a> {
    /// The comment, the imp key or the region: a string.
    Text(&'static [Step]),
    ExtType,
    /// The names of the User-fields, from the outermost.
    Ext(Vec<&'a [u8]>),
    Qual(&'a [u8]),
    Dbxref(&'a [u8]),
    Field(FieldPath<'a>),
}

impl<'a> Set<'a> {
    /// The setter of `column`, `None` for a name that is no field of a feature.
    fn of(setter: Setter, column: Column<'a>) -> Option<Self> {
        use member::{imp_feat, seq_feat, seqfeatdata};
        const COMMENT: &[Step] = &[Step::Field(seq_feat::COMMENT)];
        const IMP_KEY: &[Step] = &[
            Step::Field(seq_feat::DATA),
            Step::Field(seqfeatdata::IMP),
            Step::Field(imp_feat::KEY),
        ];
        const REGION: &[Step] = &[
            Step::Field(seq_feat::DATA),
            Step::Field(seqfeatdata::REGION),
        ];
        let name = column.field_name().unwrap_or_default();
        // The name after its letter and dot (`substr(2)`).
        let rest = name.get(2..).unwrap_or_default();
        Some(match setter {
            Setter::Comment => Set::Text(COMMENT),
            Setter::ImpKey => Set::Text(IMP_KEY),
            Setter::Region => Set::Text(REGION),
            Setter::ExtType => Set::ExtType,
            Setter::Ext => Set::Ext(rest.split(|&byte| byte == b'.').collect()),
            Setter::Qual => Set::Qual(rest),
            Setter::Dbxref => Set::Dbxref(rest),
            Setter::Field => Set::Field(FieldPath::of(name)?),
        })
    }

    /// Sets the field of `feat` to the value.
    fn apply(&self, feat: &mut Value, cell: Cell<'_>) -> Result<(), RowEnd> {
        use member::{dbtag, gb_qual, seq_feat, user_object};
        let incompatible = || Err(incompatible(cell, Target::Feature));
        match self {
            Set::Text(steps) => {
                let Cell::Str(text) = cell else {
                    return incompatible();
                };
                set(feat, steps, Value::Str(text.to_vec()));
            }
            Set::ExtType => {
                let Some(id) = object_id(cell) else {
                    return incompatible();
                };
                let steps = [Step::Field(seq_feat::EXT), Step::Field(user_object::TYPE)];
                set(feat, &steps, id);
            }
            Set::Ext(names) => set_ext(feat, names, cell),
            Set::Qual(name) => {
                let Cell::Str(text) = cell else {
                    return incompatible();
                };
                let qual = sequence([
                    (gb_qual::QUAL, Some(Value::Str(name.to_vec()))),
                    (gb_qual::VAL, Some(Value::Str(text.to_vec()))),
                ]);
                append(feat, seq_feat::QUAL, qual);
            }
            Set::Dbxref(db) => {
                let Some(tag) = object_id(cell) else {
                    return incompatible();
                };
                let dbtag = sequence([
                    (dbtag::DB, Some(Value::Str(db.to_vec()))),
                    (dbtag::TAG, Some(tag)),
                ]);
                append(feat, seq_feat::DBXREF, dbtag);
            }
            Set::Field(path) => path.apply(feat, cell)?,
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:175-184
/// The Object-id of a value (`SetId`, `SetId8`, `SetStr`), `None` for a real or bytes.
fn object_id(cell: Cell<'_>) -> Option<Value> {
    use member::object_id::{ID, STR};
    let id = match cell {
        Cell::Int(id) => i64::from(id),
        Cell::Int8(id) => id,
        Cell::Str(text) => return Some(choice(STR, Value::Str(text.to_vec()))),
        Cell::Real(_) | Cell::Bytes(_) => return None,
    };
    Some(if i32::try_from(id).is_ok() {
        choice(ID, Value::Int(id))
    } else {
        choice(STR, Value::Str(id.to_string().into_bytes()))
    })
}

/// The label of a User-field named `name`.
fn label(name: &[u8]) -> Value {
    choice(member::object_id::STR, Value::Str(name.to_vec()))
}

/// The data of a User-field set to a value (an `Int8` cut to `int`).
fn user_data(cell: Cell<'_>) -> Value {
    use member::user_field::data::{INT, OS, REAL, STR};
    match cell {
        Cell::Int(value) => choice(INT, Value::Int(i64::from(value))),
        Cell::Int8(value) => choice(INT, Value::Int(i64::from(value as i32))),
        Cell::Real(value) => choice(REAL, Value::Real(value)),
        Cell::Str(text) => choice(STR, Value::Str(text.to_vec())),
        Cell::Bytes(bytes) => choice(OS, Value::Octets(bytes.to_vec())),
    }
}

/// A new User-field of the feature's `ext` (`CSeqTableSetExt::x_SetField`): in the first
/// User-field of each outer name that holds fields, made when there is none.
fn set_ext(feat: &mut Value, names: &[&[u8]], cell: Cell<'_>) {
    use member::{seq_feat, user_field, user_object};
    let (name, outer) = names.split_last().expect("a name");
    let user_field = |name: &[u8], data: Value| {
        sequence([
            (user_field::LABEL, Some(label(name))),
            (user_field::DATA, Some(data)),
        ])
    };
    let mut fields = enter(
        enter(feat, Step::Field(seq_feat::EXT)),
        Step::Field(user_object::DATA),
    );
    for name in outer {
        let Value::List(items) = fields else {
            unreachable!("User-fields are a list");
        };
        let held = |field: &Value| {
            matches!(field.member(user_field::DATA.index()),
                Some(Value::Choice(at, _)) if *at == user_field::data::FIELDS.at)
                && field.member(user_field::LABEL.index()) == Some(&label(name))
        };
        let at = items.iter().position(held).unwrap_or_else(|| {
            let none = choice(user_field::data::FIELDS, Value::List(Vec::new()));
            items.push(user_field(name, none));
            items.len() - 1
        });
        fields = enter(
            enter(&mut items[at], Step::Field(user_field::DATA)),
            Step::Field(user_field::data::FIELDS),
        );
    }
    push(fields, user_field(name, user_data(cell)));
}

/// A step from a value to one inside it.
#[derive(Clone, Copy, Debug)]
enum Step {
    /// The member of a SEQUENCE, or the variant of a CHOICE.
    Field(M),
    /// A new element, of this type, of a list.
    Element(u16),
}

/// The field that the name of a column is the path of (`CSeqTableSetAnyObjField`).
struct FieldPath<'a> {
    steps: Vec<Step>,
    end: PathEnd<'a>,
    /// Why LOSAT does not set the field.
    refusal: Option<RowRefusal>,
    name: &'a [u8],
}

/// Where a path ends.
enum PathEnd<'a> {
    /// At a value of a primitive type.
    Primitive(u16),
    /// At a SEQUENCE, CHOICE or named list, which an integer only makes.
    Class(u16),
    /// At a User-field, by a name that is no member: its label.
    UserField(&'a [u8]),
}

impl<'a> FieldPath<'a> {
    /// The path `name` from a Seq-feat, `None` where NCBI finds no such field (and drops the
    /// column).
    fn of(name: &'a [u8]) -> Option<Self> {
        let mut steps = Vec::new();
        let mut ty = named::SEQ_FEAT;
        let mut rest = name;
        let end = loop {
            let info = resolved(ty);
            let is_sequence = matches!(info.kind, Kind::Sequence(_));
            let list = match info.kind {
                Kind::List { element, .. } => Some(element),
                Kind::Sequence(_) | Kind::Choice(_) => None,
                _ if rest.is_empty() => break PathEnd::Primitive(ty),
                _ => return None,
            };
            if let Some(element) = list.filter(|_| info.name().is_empty()) {
                steps.push(Step::Element(element));
                ty = element;
                continue;
            }
            if rest.is_empty() {
                break PathEnd::Class(ty);
            }
            let dot = rest.iter().position(|&byte| byte == b'.');
            let first = &rest[..dot.unwrap_or(rest.len())];
            rest = dot.map_or(&[][..], |dot| &rest[dot + 1..]);
            if let Some(element) = list {
                // NCBI's class of a named list has one member, without a name.
                if !first.is_empty() {
                    return None;
                }
                steps.push(Step::Element(element));
                ty = element;
                continue;
            }
            let found = members(ty)
                .iter()
                .position(|member| member.name().as_bytes() == first);
            match found {
                Some(at) => {
                    let of = ty;
                    ty = members(of)[at].ty;
                    let at = at as u16;
                    steps.push(Step::Field(M { of, at, ty }));
                }
                None if is_sequence && is_type(ty, named::USER_FIELD) => {
                    if first.is_empty() {
                        break PathEnd::Class(ty);
                    }
                    break PathEnd::UserField(first);
                }
                None => return None,
            }
        };
        use member::seq_feat::{LOCATION, PRODUCT};
        let in_seq_id = |step: &Step| match *step {
            Step::Field(m) => is_type(m.ty, named::SEQ_ID),
            Step::Element(ty) => is_type(ty, named::SEQ_ID),
        };
        let refusal = match steps.first() {
            Some(Step::Field(m)) if [LOCATION.at, PRODUCT.at].contains(&m.at) => {
                Some(RowRefusal::Location(name.to_vec()))
            }
            _ if steps.iter().any(in_seq_id) => Some(RowRefusal::SeqId(name.to_vec())),
            _ => None,
        };
        Some(FieldPath {
            steps,
            end,
            refusal,
            name,
        })
    }

    /// `SetObjectField` of the feature.
    fn apply(&self, feat: &mut Value, cell: Cell<'_>) -> Result<(), RowEnd> {
        use member::{seq_feat, user_field};
        if let Some(refusal) = &self.refusal {
            return Err(RowEnd::Refuse(refusal.clone()));
        }
        let leaf = match self.end {
            PathEnd::Primitive(ty) => Some(primitive(ty, cell)?),
            PathEnd::Class(_) if !matches!(cell, Cell::Int(_) | Cell::Int8(_)) => {
                return Err(serial_throw(
                    "src/serial/objectinfo.cpp",
                    46,
                    "CSerialException::eInvalidData",
                    "ncbi::CObjectTypeInfo::WrongTypeFamily",
                    "wrong type family",
                ))
            }
            _ => None,
        };
        if let Some(leaf) = leaf {
            set(feat, &self.steps, leaf);
            return Ok(());
        }
        let mut at = &mut *feat;
        for &step in &self.steps {
            at = enter(at, step);
        }
        match self.end {
            PathEnd::UserField(name) => {
                at.set_member(user_field::LABEL.index(), label(name));
                at.set_member(user_field::DATA.index(), user_data(cell));
            }
            PathEnd::Class(ty) if is_choice(ty) && matches!(at, Value::Null) => {
                match self.steps[..] {
                    [Step::Field(seq_feat::DATA)] => {
                        feat.take_member(seq_feat::DATA.index());
                    }
                    _ => {
                        return Err(RowEnd::Refuse(RowRefusal::NoVariant(self.name.to_vec())));
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }
}

/// Whether `ty` is the type `named`, or another name of it.
fn is_type(ty: u16, named: u16) -> bool {
    std::ptr::eq(resolved(ty), type_info(named))
}

fn is_choice(ty: u16) -> bool {
    matches!(resolved(ty).kind, Kind::Choice(_))
}

/// The variant `m` holding `value`.
fn choice(m: M, value: Value) -> Value {
    Value::Choice(m.at, Box::new(value))
}

/// A SEQUENCE of the members that have a value.
fn sequence<const N: usize>(members: [(M, Option<Value>); N]) -> Value {
    let mut made = Value::Sequence(Vec::with_capacity(N));
    for (m, value) in members {
        if let Some(value) = value {
            made.set_member(m.index(), value);
        }
    }
    made
}

/// A new value of the type `ty`; `Null` for a CHOICE without a variant and for a primitive type,
/// whose value the caller sets.
fn empty(ty: u16) -> Value {
    match resolved(ty).kind {
        Kind::Sequence(_) => Value::Sequence(Vec::new()),
        // The lists of numbers as the reader keeps them (`Value::Int4s`, `Ints`, `Reals`).
        Kind::List { element, .. } => match resolved(element).kind {
            Kind::Integer(Storage::Int2 | Storage::Int4 | Storage::Position) => {
                Value::Int4s(Vec::new())
            }
            Kind::Integer(_) => Value::Ints(Vec::new()),
            Kind::Real => Value::Reals(Vec::new()),
            _ => Value::List(Vec::new()),
        },
        _ => Value::Null,
    }
}

/// The value one step inside `value`, made when it is not there. A CHOICE keeps the content of a
/// variant that is selected again.
fn enter(value: &mut Value, step: Step) -> &mut Value {
    match step {
        Step::Field(m) if is_choice(m.of) => {
            if !matches!(value, Value::Choice(at, _) if *at == m.at) {
                *value = choice(m, empty(m.ty));
            }
            match value {
                Value::Choice(_, inner) => inner,
                _ => unreachable!("set above"),
            }
        }
        Step::Field(m) => {
            if value.member(m.index()).is_none() {
                value.set_member(m.index(), empty(m.ty));
            }
            match value {
                Value::Sequence(set) => set
                    .iter_mut()
                    .find_map(|(at, inner)| (*at == m.at).then_some(inner))
                    .expect("set above"),
                _ => unreachable!("a member of a SEQUENCE"),
            }
        }
        Step::Element(ty) => {
            push(value, empty(ty));
            match value {
                Value::List(items) => items.last_mut().expect("pushed above"),
                _ => unreachable!("a list of values"),
            }
        }
    }
}

/// Appends `item` to a list, in the form of its elements.
fn push(list: &mut Value, item: Value) {
    match (list, &item) {
        (Value::Int4s(numbers), Value::Int(number)) => numbers.push(*number as i32),
        (Value::Ints(numbers), Value::Int(number)) => numbers.push(*number),
        (Value::Reals(numbers), Value::Real(number)) => numbers.push(*number),
        (Value::List(items), _) => items.push(item),
        (list, _) => unreachable!("an element of a list, not {list:?}"),
    }
}

/// Appends `item` to the list member `m` of the feature.
fn append(feat: &mut Value, m: M, item: Value) {
    push(enter(feat, Step::Field(m)), item);
}

/// Sets the value at the end of `steps` to `leaf`.
fn set(feat: &mut Value, steps: &[Step], leaf: Value) {
    let (&last, way) = steps.split_last().expect("a field of the feature");
    let mut at = feat;
    for &step in way {
        at = enter(at, step);
    }
    match last {
        Step::Element(_) => push(at, leaf),
        Step::Field(_) => *enter(at, last) = leaf,
    }
}

// NCBI reference (598d8ae6): c++/src/serial/stdtypes.cpp:427-524, 786-866, 1229, 1463-1476, 1613-1650
// NCBI reference (598d8ae6): c++/src/serial/enumerated.cpp:123-160, 334-343, 370-407
/// A value of the primitive type `ty` set to the cell (`SetValueInt`, `SetValueInt8`,
/// `SetValueDouble`, `SetValueString`, `SetValueOctetString`).
fn primitive(ty: u16, cell: Cell<'_>) -> Result<Value, RowEnd> {
    let number = match cell {
        Cell::Int(value) => Some(i64::from(value)),
        Cell::Int8(value) => Some(value),
        _ => None,
    };
    match (&resolved(ty).kind, number, cell) {
        (&Kind::Integer(storage), Some(value), _) => {
            let fits = match storage {
                Storage::Int2 => i16::try_from(value).is_ok(),
                Storage::Int4 | Storage::Position => i32::try_from(value).is_ok(),
                Storage::Uint4 | Storage::UnsignedPosition => u32::try_from(value).is_ok(),
                Storage::Int8 => true,
            };
            if fits {
                Ok(Value::Int(value))
            } else {
                Err(integer_overflow())
            }
        }
        (&Kind::Enumerated { integer, values }, Some(value), _) => {
            let Ok(narrow) = i32::try_from(value) else {
                return Err(if integer {
                    integer_overflow()
                } else {
                    serial_throw(
                        "src/serial/enumerated.cpp",
                        377,
                        "CSerialException::eOverflow",
                        "ncbi::CEnumeratedTypeInfo::SetValueInt8",
                        "overflow error",
                    )
                });
            };
            if integer || values.values().iter().any(|named| named.value == narrow) {
                Ok(Value::Enum(narrow))
            } else {
                Err(not_named(
                    156,
                    "ncbi::CEnumeratedTypeValues::FindName",
                    narrow.to_string().as_bytes(),
                ))
            }
        }
        (&Kind::Enumerated { values, .. }, None, Cell::Str(name)) => {
            // The name as it is, then with a capital first letter.
            let mut capital = name.to_vec();
            if let Some(first) = capital.first_mut() {
                first.make_ascii_uppercase();
            }
            [name, &capital[..]]
                .into_iter()
                .find_map(|name| values.values().iter().find(|named| named.is_named(name)))
                .map(|named| Value::Enum(named.value))
                .ok_or_else(|| not_named(133, "ncbi::CEnumeratedTypeValues::FindValue", name))
        }
        (Kind::String(_), None, Cell::Str(text)) => Ok(Value::Str(text.to_vec())),
        (Kind::Octets, None, Cell::Str(bytes) | Cell::Bytes(bytes)) => {
            Ok(Value::Octets(bytes.to_vec()))
        }
        (Kind::Real, None, Cell::Real(value)) => Ok(Value::Real(value)),
        _ => Err(serial_throw(
            "src/serial/stdtypes.cpp",
            1465,
            "CSerialException::eInvalidData",
            "ncbi::ThrowIncompatibleValue",
            "incompatible value",
        )),
    }
}

fn serial_throw(
    file: &'static str,
    line: u32,
    kind: &'static str,
    function: &'static str,
    message: impl Into<Vec<u8>>,
) -> RowEnd {
    let site = ThrowSite {
        file,
        line,
        kind,
        function: Some(function),
    };
    RowEnd::Exception(NcbiException::new(site, message))
}

fn integer_overflow() -> RowEnd {
    serial_throw(
        "src/serial/stdtypes.cpp",
        1475,
        "CSerialException::eOverflow",
        "ncbi::ThrowIntegerOverflow",
        "integer overflow",
    )
}

/// The throw of a value or name that an ENUMERATED does not have.
fn not_named(line: u32, function: &'static str, value: &[u8]) -> RowEnd {
    serial_throw(
        "src/serial/enumerated.cpp",
        line,
        "CSerialException::eInvalidData",
        function,
        [b"invalid value of enumerated type: ", value].concat(),
    )
}

fn setter_throw(line: u32, function: &'static str, message: impl Into<Vec<u8>>) -> RowEnd {
    serial_throw(
        "src/objmgr/seq_table_setters.cpp",
        line,
        "CAnnotException::eOtherError",
        function,
        message,
    )
}

/// The throw of a setter that does not take the value (the setters' base classes).
fn incompatible(cell: Cell<'_>, target: Target) -> RowEnd {
    let (feat_line, loc_line, feat_function, loc_function, value) = match cell {
        Cell::Int(value) => (
            58,
            99,
            "ncbi::objects::CSeqTableSetFeatField::SetInt",
            "ncbi::objects::CSeqTableSetLocField::SetInt",
            value.to_string().into_bytes(),
        ),
        Cell::Int8(value) => (
            65,
            106,
            "ncbi::objects::CSeqTableSetFeatField::SetInt8",
            "ncbi::objects::CSeqTableSetLocField::SetInt8",
            value.to_string().into_bytes(),
        ),
        Cell::Real(value) => (
            72,
            113,
            "ncbi::objects::CSeqTableSetFeatField::SetReal",
            "ncbi::objects::CSeqTableSetLocField::SetReal",
            crate::report::pairwise::cpp_default_double(value).into_bytes(),
        ),
        Cell::Str(value) => (
            79,
            120,
            "ncbi::objects::CSeqTableSetFeatField::SetString",
            "ncbi::objects::CSeqTableSetLocField::SetString",
            value.to_vec(),
        ),
        Cell::Bytes(_) => (
            86,
            0,
            "ncbi::objects::CSeqTableSetFeatField::SetBytes",
            "",
            b"vector<char>".to_vec(),
        ),
    };
    let (line, function, kind) = match target {
        Target::Feature => (feat_line, feat_function, "Seq-feat"),
        Target::Location => (loc_line, loc_function, "Seq-loc"),
    };
    let mut message = format!("Incompatible {kind} field value: ").into_bytes();
    message.extend_from_slice(&value);
    setter_throw(line, function, message)
}

// NCBI reference (598d8ae6): c++/src/objects/seqtable/SeqTable_multi_data.cpp:591-616, 671-696
/// The throw of `GetStringPtr` or `GetBytesPtr` of an `int-delta`.
fn no_pointer(line: u32, getter: &str, to: &str) -> Stop {
    let site = ThrowSite {
        file: "src/objects/seq/../seqtable/SeqTable_multi_data.cpp",
        line,
        kind: "CSeqTableException::eIncompatibleValueType",
        function: None,
    };
    Stop::exception(NcbiException::new(
        site,
        format!("CSeqTable_multi_data::{getter}() data cannot be converted to {to}"),
    ))
}

#[cfg(test)]
#[path = "table_row_tests.rs"]
mod table_row_tests;
