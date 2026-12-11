use super::*;

// The rules themselves are tested with `PathRules::create_absolute_path`
// (`blastinput::ncbi_environment`'s tests); here, the build reads them in the process's own
// working directory, by the rules of its platform.
#[test]
fn a_relative_name_is_joined_to_the_process_s_directory() {
    let here = std::env::current_dir().unwrap();
    let here = here.to_string_lossy();
    let separator = std::path::MAIN_SEPARATOR;
    assert_eq!(
        String::from_utf8(create_absolute_path(b"n").unwrap()).unwrap(),
        format!("{}{separator}n", here.trim_end_matches(separator))
    );
    assert_eq!(
        String::from_utf8(create_absolute_path(b"sub/./n/").unwrap()).unwrap(),
        format!(
            "{}{separator}sub{separator}n",
            here.trim_end_matches(separator)
        )
    );
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:674-675
/// On Windows a name with a disk's ':' that is not a disk's path is `CreateAbsolutePath`'s
/// exception (by NCBI's source; no Windows run); Unix reads it as any other relative name.
#[test]
fn a_name_with_a_disk_s_colon_is_refused_on_windows_only() {
    let made = create_absolute_path(b"C:db");
    if cfg!(windows) {
        let Err(WriteDbError::Exception(exception)) = made else {
            panic!("{made:?}");
        };
        assert_eq!(exception.site(), DISK_SEPARATOR);
        assert_eq!(
            exception.get_msg(),
            b"Path must not contain disk separator: C:db"
        );
    } else {
        let here = std::env::current_dir().unwrap();
        assert_eq!(
            made.unwrap(),
            format!("{}/C:db", here.to_string_lossy().trim_end_matches('/')).into_bytes()
        );
    }
}

// Values makeblastdb 2.17.0 printed in "added N sequences in T seconds."
#[test]
fn seconds_print_as_six_significant_digits() {
    assert_eq!(format_seconds(0.000254154), "0.000254154");
    assert_eq!(format_seconds(0.00107908), "0.00107908");
    assert_eq!(format_seconds(0.0001719), "0.0001719");
    assert_eq!(format_seconds(0.000169992), "0.000169992");
    assert_eq!(format_seconds(5.5), "5.5");
    assert_eq!(format_seconds(12.3456789), "12.3457");
    assert_eq!(format_seconds(0.00001234567), "1.23457e-05");
    assert_eq!(format_seconds(1234567.0), "1.23457e+06");
    assert_eq!(format_seconds(100.0), "100");
    assert_eq!(format_seconds(0.0), "0");
}
