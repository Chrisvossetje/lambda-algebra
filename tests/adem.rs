use lambda_algebra::{admissible, reduce, Sum, Word};

fn words(items: &[&[u8]]) -> Sum {
    items.iter().map(|word| Word::from_slice(word)).collect()
}

#[test]
fn adem_relations_reduce_to_the_admissible_basis() {
    assert_eq!(reduce(&[1, 3]), Sum::new());
    assert_eq!(reduce(&[1, 4]), words(&[&[2, 3]]));
    assert!(reduce(&[2, 7]).iter().all(|word| admissible(word)));
}
