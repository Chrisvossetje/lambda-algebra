use lambda_algebra::{basis, differential, Sum, Word, MAX_ADAMS_FILTRATION};

fn words(items: &[&[u8]]) -> Sum {
    items.iter().map(|word| Word::from_slice(word)).collect()
}

fn add_sum(left: &mut Sum, right: &Sum) {
    left.xor_assign(right);
}

#[test]
fn differential_matches_examples_in_the_exposition() {
    assert_eq!(differential(&[5]), words(&[&[3, 1]]));
    assert_eq!(differential(&[9, 1]), words(&[&[5, 3, 1], &[7, 1, 1]]));
    assert!(differential(&[3]).is_empty());
}

#[test]
fn differential_squares_to_zero_in_small_degrees() {
    for degree in 1..=12 {
        for word in basis(degree) {
            let mut square = Sum::new();
            for term in differential(&word) {
                add_sum(&mut square, &differential(&term));
            }
            assert!(square.is_empty(), "d²({word:?}) was {square:?}");
        }
    }
}

#[test]
#[should_panic(expected = "differential exceeds maximum Adams filtration 30")]
fn differential_rejects_a_term_beyond_fixed_word_storage() {
    let mut word = vec![0; MAX_ADAMS_FILTRATION];
    word[0] = 2;
    differential(&word);
}
