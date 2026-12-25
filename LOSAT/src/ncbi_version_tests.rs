use super::*;

#[test]
fn the_request_is_the_whole_word() {
    for request in [
        VersionRequest::Version,
        VersionRequest::Full,
        VersionRequest::FullXml,
        VersionRequest::FullJson,
    ] {
        assert_eq!(
            VersionRequest::of_word(request.word().as_bytes()),
            Some(request)
        );
    }
    for word in ["-version-full=1", "-version-fullx", "--version", "-Version"] {
        assert_eq!(VersionRequest::of_word(word.as_bytes()), None, "{word}");
    }
}
