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

// NCBI BLAST+ 2.17.0 (the x64-linux release) `blastn -version-full`, with LOSAT's version and
// package and without the lines of NCBI's build (line RG item E3, `E/e1/ncbi/blastn.vfull.out`).
// The first line is NCBI's, then LOSAT's name and version (the Owner 2026-12-10 「Q-VERLINE=A」),
// in `-version` and `-version-full` alike.
#[test]
fn the_full_version_is_ncbi_s_form_with_losat_s_values() {
    let blastn = crate::cli::reader::tool("blastn").unwrap();
    let package = format!(
        " Package: LOSAT {}, output compatible with blast 2.17.0\n",
        env!("CARGO_PKG_VERSION")
    );
    let line = format!(
        "blastn: 2.17.0+ compatible (LOSAT {})\n",
        env!("CARGO_PKG_VERSION")
    );
    assert_eq!(
        print(VersionRequest::Version, blastn),
        format!("{line}{package}")
    );
    assert_eq!(
        print(VersionRequest::Full, blastn),
        format!("{line}{package} Package-Config:  \n GI-64bit:  TRUE\n")
    );
    let pre = env!("CARGO_PKG_VERSION_PRE");
    let (xml_name, json_name) = if pre.is_empty() {
        (String::new(), String::new())
    } else {
        (format!(" name=\"{pre}\""), format!(", \"name\": \"{pre}\""))
    };
    let (major, minor, patch) = (
        env!("CARGO_PKG_VERSION_MAJOR"),
        env!("CARGO_PKG_VERSION_MINOR"),
        env!("CARGO_PKG_VERSION_PATCH"),
    );
    assert_eq!(
        print(
            VersionRequest::FullXml,
            crate::cli::reader::tool("rpsbproc").unwrap()
        ),
        format!(
            "<?xml version=\"1.0\"?>
<ncbi_version xmlns=\"ncbi:version\"
  xmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"
  xs:schemaLocation=\"ncbi:version ncbi_version.xsd\">
<appname>rpsbproc</appname>
<version_info major=\"{major}\" minor=\"{minor}\" patch_level=\"{patch}\"{xml_name}/>
<package name=\"LOSAT\">
<version_info major=\"{major}\" minor=\"{minor}\" patch_level=\"{patch}\"{xml_name}/>
<build_info>
</build_info>
<config></config>
</package>
<build_info>
</build_info>
</ncbi_version>
"
        )
    );
    assert_eq!(
        print(VersionRequest::FullJson, &crate::dustmasker::TOOL),
        format!(
            "{{
  \"ncbi_version\": {{
    \"appname\": \"dustmasker\",
    \"version_info\": {{\"major\": {major}, \"minor\": {minor}, \"patch_level\": {patch}{json_name}}},
    \"component\": [],
    \"package\": {{
      \"name\": \"LOSAT\",
      \"version_info\": {{\"major\": {major}, \"minor\": {minor}, \"patch_level\": {patch}{json_name}}},
      \"build_info\": {{}},
      \"config\": \"\"}},
    \"build_info\": {{}}
  }}
}}
"
        )
    );
}
