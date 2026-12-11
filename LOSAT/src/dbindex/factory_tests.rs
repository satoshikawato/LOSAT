use super::*;
use crate::dbindex::stream::{Bases, FastaStream};
use crate::ncbi_app::files::LineEnds;

/// A chunk whose end passes 2^32 (here with chunks of 2^32 - 10 letters, 5 apart) is
/// refused: NCBI's `TSeqPos` end wraps and its index reads past the sequence (line RG
/// DECISIONS KC-11d; makembindex 2.17.0 on ws, remaining-gaps-20261112/K/kc/p11d/p3 l93n,
/// l94n: SIGSEGV).
#[test]
fn a_chunk_whose_end_wraps_is_refused() {
    let options = Options {
        chunk_size: (1 << 32) - 10,
        chunk_overlap: (1 << 32) - 15,
        ..Options::default_options()
    };
    let mut map = SubjectMap::new(&options);
    map.new_sequence_init(
        Some(Rc::new(SeqData {
            bases: Bases::of_letters(&b"ACGT".repeat(5)),
            masks: Vec::new(),
            id: None,
            texts: Vec::new(),
        })),
        0,
    );
    assert!(matches!(map.add_sequence_chunk(), Ok((true, false))));
    assert!(matches!(map.add_sequence_chunk(), Ok((true, false))));
    let Err(StreamError::Refused(what)) = map.add_sequence_chunk() else {
        panic!("not refused")
    };
    assert_eq!(
        what,
        "a sequence of 11 letters or more, whose last chunk of 4,294,967,286 letters NCBI's \
             makembindex reads past the sequence's end (its end wraps at 32 bits) is not \
             supported by LOSAT's MAKEMBINDEX"
    );
}

/// NCBI writes the `-stat` file and the `.map` of `-idmap` through streams opened without
/// `ios::binary` and the index volume in binary mode: on Windows each `\n` of those two files is
/// `\r\n` (`Options::text_line_ends`), and the volume's bytes are the same on every platform.
#[test]
fn the_stat_and_map_files_are_written_in_the_text_mode_of_the_platform() {
    let dir = crate::utils::test_dir::TempDir::new(&format!(
        "losat-dbindex-factory-text-{}",
        crate::utils::test_dir::process_id()
    ));
    let made = |platform: LineEnds| {
        let path = |name: &str| dir.join(format!("{platform:?}.{name}"));
        let name = |name: &str| crate::utils::os_bytes::path_bytes(&path(name)).into_owned();
        let options = Options {
            idmap: true,
            hkey_width: 8,
            stat_file_name: Some(name("stat")),
            text_line_ends: platform,
            ..Options::default_options()
        };
        let fasta = b">s1 first\nACGTACGTTTGACCATGACA\n>s2 second\nGGGTACCATTTACAGGATCC\n";
        let mut input = FastaStream::new(Box::new(&fasta[..]), true);
        let mut stop = 2;
        let end = make_index(
            &mut input,
            &name("idx"),
            0,
            &mut stop,
            &options,
            &mut |_| true,
            &mut |_| true,
        );
        assert!(matches!(end, Ok(StreamEnd::Written)), "{platform:?}");
        assert_eq!(stop, 2);
        let read = |name: &str| std::fs::read(path(name)).unwrap();
        (read("idx"), read("stat"), read("idx.map"))
    };
    let (idx, stat, map) = made(LineEnds::Unix);
    assert!(stat.contains(&b'\n') && map.contains(&b'\n') && !map.contains(&b'\r'));
    assert_eq!(
        made(LineEnds::Darwin),
        (idx.clone(), stat.clone(), map.clone())
    );
    assert_eq!(
        made(LineEnds::Windows),
        (
            idx,
            LineEnds::Windows.text_file_bytes(&stat).into_owned(),
            LineEnds::Windows.text_file_bytes(&map).into_owned()
        )
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
