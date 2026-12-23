//! The program `hrpd-pcr`.

use std::path::Path;
use std::process::Command;

const MOMENTS: &str = include_str!("../../hrpd-pcr/tests/data/magnetic.pcr");

#[test]
fn the_program_names_its_option_for_the_table() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("table-option");
    std::fs::create_dir_all(&folder).unwrap();
    let [pcr, table, out] = ["a.pcr", "table.json", "out"].map(|name| folder.join(name));
    std::fs::write(&pcr, MOMENTS).unwrap();
    std::fs::write(&table, "{}").unwrap();
    let said = |with_table: bool| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd-pcr"));
        command.arg("convert").arg(&pcr).arg("--out").arg(&out);
        if with_table {
            command.arg("--magnetic-form-factors").arg(&table);
        }
        let output = command.output().unwrap();
        assert!(!output.status.success());
        String::from_utf8(output.stderr).unwrap()
    };
    assert!(said(false).contains("give it with --magnetic-form-factors"));
    assert!(said(true).contains("given with --magnetic-form-factors"));
}
