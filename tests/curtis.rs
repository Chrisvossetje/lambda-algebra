use lambda_algebra::{algebraic_ehp, basis, differential, format_table, MAX_DEGREE};

#[test]
fn early_entries_match_the_reference() {
    let table = algebraic_ehp(9);
    assert!(table.survivors.iter().any(|entry| *entry.word == [1]));
    assert!(table.survivors.iter().any(|entry| *entry.word == [3]));
    assert!(table.survivors.iter().any(|entry| *entry.word == [3, 3]));
    assert!(table.tags.iter().any(|entry| {
        *entry.target == [3, 1]
            && *entry.source == [5]
            && entry.target_extra_terms == 0
            && entry.source_extra_terms == 0
    }));
    assert!(table.tags.iter().any(|entry| {
        *entry.target == [7, 1, 1] && *entry.source == [9, 1] && entry.target_extra_terms == 1
    }));
}

#[test]
fn table_matches_the_reference_prefix() {
    const MAX_STEM: u32 = 18;
    let expected = include_str!("../classic-curtis-table.txt")
        .lines()
        .filter(|line| {
            line.strip_prefix("((")
                .and_then(|line| line.split_whitespace().next())
                .and_then(|stem| stem.parse::<u32>().ok())
                .is_some_and(|stem| stem <= MAX_STEM)
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";

    assert_eq!(format_table(&algebraic_ehp(MAX_STEM)), expected);
}

#[test]
fn increasing_the_stem_cutoff_does_not_change_earlier_entries() {
    const SMALLER_STEM: u32 = 17;
    let smaller = algebraic_ehp(SMALLER_STEM);
    let mut truncated = algebraic_ehp(SMALLER_STEM + 1);
    truncated
        .tags
        .retain(|tag| tag.target.stem() <= SMALLER_STEM);
    truncated
        .survivors
        .retain(|survivor| survivor.word.stem() <= SMALLER_STEM);

    assert_eq!(smaller, truncated);
}

#[test]
fn zero_stem_is_empty() {
    assert_eq!(algebraic_ehp(0), Default::default());
}

#[test]
fn generated_basis_and_its_differential_are_odd_ending() {
    for degree in 1..=16 {
        for word in basis(degree)
            .into_iter()
            .filter(|word| word.last().is_some_and(|entry| entry % 2 == 1))
        {
            assert!(
                differential(&word)
                    .iter()
                    .all(|term| term.last().is_some_and(|entry| entry % 2 == 1)),
                "d({word:?}) contained a non-odd-ending term"
            );
        }
    }
}

#[test]
fn public_table_never_exposes_even_ending_words() {
    let table = algebraic_ehp(16);

    assert!(table
        .tags
        .iter()
        .all(|tag| tag.target.last().is_some_and(|entry| entry % 2 == 1)));
    assert!(table
        .survivors
        .iter()
        .all(|cycle| cycle.word.last().is_some_and(|entry| entry % 2 == 1)));
}

#[test]
#[should_panic(expected = "stem exceeds maximum algebraic EHP stem 55")]
fn rejects_an_incomplete_filtration_range() {
    algebraic_ehp(MAX_DEGREE + 1);
}
