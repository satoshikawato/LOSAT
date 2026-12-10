//! The link mode of the `losat` executable on a Linux glibc target (`build.rs`, the one owner of the
//! rule): non-PIE (`ET_EXEC`), with no `R_*_RELATIVE` relocation, so that the dynamic loader
//! writes no RELRO page and reads no `.rela.dyn` page when LOSAT starts. A PIE build of 0.2.0 had
//! some 25,000 such relocations (about 460 KiB of RELRO written in every run). No NCBI
//! counterpart: NCBI BLAST+ 2.17.0's own Linux binaries are `ET_EXEC` too. The ELF file is read
//! here (64-bit little-endian, x86-64 and AArch64), so no tool needs to be installed.

#[cfg(all(
    target_os = "linux",
    target_env = "gnu",
    not(target_feature = "crt-static")
))]
mod linux_gnu {
    use std::fs::File;
    use std::os::unix::fs::FileExt;

    const ET_EXEC: u16 = 2;
    const EM_X86_64: u16 = 62;
    const EM_AARCH64: u16 = 183;
    const SHT_RELA: u32 = 4;
    const SHT_REL: u32 = 9;

    fn read_at(file: &File, offset: u64, len: usize) -> Vec<u8> {
        let mut buf = vec![0u8; len];
        file.read_exact_at(&mut buf, offset)
            .expect("read the losat executable");
        buf
    }

    fn u16_at(buf: &[u8], at: usize) -> u16 {
        u16::from_le_bytes(buf[at..at + 2].try_into().unwrap())
    }

    fn u32_at(buf: &[u8], at: usize) -> u32 {
        u32::from_le_bytes(buf[at..at + 4].try_into().unwrap())
    }

    fn u64_at(buf: &[u8], at: usize) -> u64 {
        u64::from_le_bytes(buf[at..at + 8].try_into().unwrap())
    }

    #[test]
    fn losat_is_non_pie_without_relative_relocations() {
        let path = env!("CARGO_BIN_EXE_losat");
        let file = File::open(path).expect("open the losat executable");
        let header = read_at(&file, 0, 64);
        assert_eq!(&header[..4], b"\x7fELF", "{path}: not an ELF file");
        assert_eq!(
            (header[4], header[5]),
            (2, 1),
            "{path}: not 64-bit little-endian ELF"
        );
        let e_type = u16_at(&header, 16);
        let relative = match u16_at(&header, 18) {
            EM_X86_64 => 8,     // R_X86_64_RELATIVE
            EM_AARCH64 => 1027, // R_AARCH64_RELATIVE
            machine => panic!("{path}: e_machine {machine}, not x86-64 or AArch64"),
        };
        assert_eq!(
            e_type, ET_EXEC,
            "{path}: e_type {e_type}, not ET_EXEC (2): the executable is not linked non-PIE (build.rs)"
        );
        let shoff = u64_at(&header, 0x28);
        let shentsize = usize::from(u16_at(&header, 0x3a));
        let shnum = usize::from(u16_at(&header, 0x3c));
        assert!(shoff > 0 && shnum > 0, "{path}: no section headers");
        let sections = read_at(&file, shoff, shentsize * shnum);
        let mut relocations = 0usize;
        let mut relative_relocations = 0usize;
        for section in sections.chunks_exact(shentsize) {
            let sh_type = u32_at(section, 4);
            if sh_type != SHT_RELA && sh_type != SHT_REL {
                continue;
            }
            let (offset, size, entsize) = (
                u64_at(section, 0x18),
                u64_at(section, 0x20),
                u64_at(section, 0x38),
            );
            assert!(
                entsize >= 16,
                "{path}: relocation section with entry size {entsize}"
            );
            let entsize = usize::try_from(entsize).unwrap();
            let table = read_at(&file, offset, usize::try_from(size).unwrap());
            for entry in table.chunks_exact(entsize) {
                relocations += 1;
                // ELF64 r_info: symbol << 32 | type.
                if u64_at(entry, 8) & 0xffff_ffff == relative {
                    relative_relocations += 1;
                }
            }
        }
        assert_eq!(
            relative_relocations, 0,
            "{path}: {relative_relocations} of {relocations} relocations are R_*_RELATIVE (build.rs links non-PIE)"
        );
    }
}
