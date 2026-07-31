use std::{
    collections::{BTreeMap, HashSet},
    io,
    path::{Path, PathBuf},
};

use crate::{
    CurtisTable, Product, SphereMultiplicationTable, Survivor, Tag, UnstableMultiplicationTable,
    Word,
};

pub fn format_word(word: &[u8]) -> String {
    let entries = word.iter().map(u8::to_string).collect::<Vec<_>>().join(" ");
    format!("#({entries})")
}

pub fn format_table(table: &CurtisTable) -> String {
    enum Entry<'a> {
        Tag(&'a Tag),
        Survivor(&'a Survivor),
    }

    let mut entries = Vec::new();
    entries.extend(table.tags.iter().map(Entry::Tag));
    entries.extend(table.survivors.iter().map(Entry::Survivor));
    entries.sort_by_key(|entry| match entry {
        Entry::Tag(tag) => (tag.target.stem(), tag.target.len(), tag.target),
        Entry::Survivor(cycle) => (cycle.word.stem(), cycle.word.len(), cycle.word),
    });

    let mut output = String::new();
    for entry in entries {
        match entry {
            Entry::Tag(tag) => output.push_str(&format!(
                "(({} {}) {} {} {} {})\n",
                tag.target.stem(),
                tag.target.len(),
                format_word(&tag.target),
                tag.target_extra_terms,
                format_word(&tag.source),
                tag.source_extra_terms
            )),
            Entry::Survivor(cycle) => output.push_str(&format!(
                "(({} {}) {} {})\n",
                cycle.word.stem(),
                cycle.word.len(),
                format_word(&cycle.word),
                cycle.extra_terms
            )),
        }
    }
    output
}

fn format_multiplication_section(
    rows: &[Word],
    columns: &[Word],
    cells: &[Vec<Product>],
) -> String {
    let mut output_rows = Vec::with_capacity(rows.len() + 1);
    let mut header = vec![String::from("left\\right")];
    header.extend(columns.iter().map(|word| format_word(word)));
    output_rows.push(header);
    for (row, cells) in rows.iter().zip(cells) {
        let mut fields = vec![format_word(row)];
        fields.extend(cells.iter().map(|cell| {
            match cell {
                Product::Known(sum) if sum.is_empty() => String::from("0"),
                Product::Known(sum) => sum
                    .iter()
                    .map(|word| format_word(word))
                    .collect::<Vec<_>>()
                    .join(" + "),
                Product::OutOfRange => String::from("-"),
            }
        }));
        output_rows.push(fields);
    }

    let widths = (0..columns.len() + 1)
        .map(|column| {
            output_rows
                .iter()
                .map(|row| row[column].len())
                .max()
                .unwrap()
        })
        .collect::<Vec<_>>();
    let mut output = String::new();
    for row in output_rows {
        for (column, field) in row.iter().enumerate() {
            output.push_str(field);
            if column + 1 < row.len() {
                output.extend(std::iter::repeat_n(' ', widths[column] - field.len()));
                output.push('\t');
            }
        }
        output.push('\n');
    }
    output
}

pub fn format_unstable_multiplication_files(
    table: &UnstableMultiplicationTable,
) -> Vec<(u32, String)> {
    let mut by_target = BTreeMap::<u32, Vec<&SphereMultiplicationTable>>::new();
    for section in &table.sections {
        by_target
            .entry(section.target_sphere)
            .or_default()
            .push(section);
    }

    by_target
        .into_iter()
        .map(|(target, sections)| {
            let mut output = format!("target S^{target}\n");
            for section in sections {
                output.push('\n');
                output.push_str(&format!("middle S^{}\n", section.middle_sphere));
                output.push_str(&format_multiplication_section(
                    &section.rows,
                    &section.columns,
                    &section.cells,
                ));
            }
            (target, output)
        })
        .collect()
}

pub fn write_outputs(basis: &str, table: &UnstableMultiplicationTable) -> io::Result<()> {
    let multiplication = format_unstable_multiplication_files(table);
    let directory = Path::new("multiplication");
    std::fs::create_dir_all(directory)?;
    std::fs::write("basis.txt", basis)?;
    let current = multiplication
        .iter()
        .map(|(sphere, output)| {
            let path = directory.join(format!("sphere-{sphere}.tsv"));
            std::fs::write(&path, output)?;
            Ok(path)
        })
        .collect::<io::Result<HashSet<PathBuf>>>()?;
    for entry in std::fs::read_dir(directory)? {
        let path = entry?.path();
        let generated = path
            .file_name()
            .and_then(|name| name.to_str())
            .and_then(|name| name.strip_prefix("sphere-"))
            .and_then(|name| name.strip_suffix(".tsv"))
            .is_some_and(|sphere| sphere.parse::<u32>().is_ok());
        if generated && path.is_file() && !current.contains(&path) {
            std::fs::remove_file(path)?;
        }
    }
    Ok(())
}
