use lambda_algebra::{Sum, Word};

fn word(entry: u8) -> Word {
    Word::from_slice(&[entry])
}

#[test]
fn collection_sorts_and_cancels_repeated_terms_mod_two() {
    let sum = [word(3), word(1), word(2), word(3), word(3), word(2)]
        .into_iter()
        .collect::<Sum>();

    assert_eq!(sum.iter().copied().collect::<Vec<_>>(), [word(1), word(3)]);
}

#[test]
fn xor_is_sorted_symmetric_difference() {
    let mut left = [word(1), word(3), word(4)].into_iter().collect::<Sum>();
    let right = [word(2), word(3), word(4), word(5)]
        .into_iter()
        .collect::<Sum>();

    left.xor_assign(&right);

    assert_eq!(
        left.iter().copied().collect::<Vec<_>>(),
        [word(1), word(2), word(5)]
    );
    assert!(left.windows(2).all(|pair| pair[0] < pair[1]));
}

#[test]
fn self_addition_cancels_every_term() {
    let mut sum = [word(1), word(2)].into_iter().collect::<Sum>();
    let copy = sum.clone();

    sum.xor_assign(&copy);
    assert!(sum.is_empty());
}
