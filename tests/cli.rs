use std::{
    fs,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

fn temporary_directory(name: &str) -> std::path::PathBuf {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path = std::env::temp_dir().join(format!(
        "lambda-algebra-{name}-{}-{nonce}",
        std::process::id()
    ));
    fs::create_dir(&path).unwrap();
    path
}

#[test]
fn cli_writes_ehp_and_multiplication_outputs() {
    let directory = temporary_directory("stem");
    fs::create_dir(directory.join("multiplication")).unwrap();
    fs::write(directory.join("multiplication/sphere-99.tsv"), "stale").unwrap();
    fs::write(directory.join("multiplication/notes.txt"), "keep").unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_lambda-algebra"))
        .arg("4")
        .current_dir(&directory)
        .output()
        .unwrap();

    assert!(output.status.success());
    assert!(fs::read_to_string(directory.join("basis.txt"))
        .unwrap()
        .contains("((3 1) #(3) 0)"));
    assert!(
        fs::read_to_string(directory.join("multiplication/sphere-4.tsv"))
            .unwrap()
            .starts_with("target S^4\n")
    );
    assert!(!directory.join("multiplication/sphere-99.tsv").exists());
    assert_eq!(
        fs::read_to_string(directory.join("multiplication/notes.txt")).unwrap(),
        "keep"
    );
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn cli_supports_degreewise_resolution() {
    let directory = temporary_directory("degree");
    let output = Command::new(env!("CARGO_BIN_EXE_lambda-algebra"))
        .args(["8", "--degree"])
        .current_dir(&directory)
        .output()
        .unwrap();

    assert!(output.status.success());
    assert!(directory.join("basis.txt").exists());
    assert!(directory.join("multiplication/sphere-8.tsv").exists());
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn cli_does_not_restore_full_output_mode() {
    let output = Command::new(env!("CARGO_BIN_EXE_lambda-algebra"))
        .args(["8", "--full"])
        .output()
        .unwrap();

    assert!(!output.status.success());
    assert_eq!(
        String::from_utf8(output.stderr).unwrap(),
        "unknown option: --full\n"
    );
}
