use lambda_algebra::{
    format_unstable_multiplication_files, Product, SphereMultiplicationTable,
    UnstableMultiplicationTable, Word,
};

#[test]
fn multiplication_formatter_groups_sections_by_target_sphere() {
    let word = |entries: &[u8]| Word::from_slice(entries);
    let table = UnstableMultiplicationTable {
        sections: vec![SphereMultiplicationTable {
            target_sphere: 4,
            middle_sphere: 7,
            rows: vec![word(&[3])],
            columns: vec![word(&[1])],
            cells: vec![vec![Product::Known([word(&[3, 1])].into_iter().collect())]],
        }],
    };

    let files = format_unstable_multiplication_files(&table);
    assert_eq!(files.len(), 1);
    assert_eq!(files[0].0, 4);
    assert!(files[0].1.contains("middle S^7\n"));
    assert!(files[0].1.contains("#(3 1)"));
}
