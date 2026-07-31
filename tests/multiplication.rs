use lambda_algebra::{CurtisComputation, Product, Sum, Word};

fn word(entries: &[u8]) -> Word {
    Word::from_slice(entries)
}

#[test]
fn completed_cycles_are_used_for_products() {
    let computation = CurtisComputation::through_degree(10);
    let homology = computation.homology(11);

    assert_eq!(
        computation.compose(11, &word(&[0]), &word(&[7])),
        Some([word(&[6, 1])].into_iter().collect::<Sum>())
    );
    let class = homology.class(&word(&[6, 1])).unwrap();
    assert_eq!(
        class.cycle,
        [word(&[4, 3]), word(&[6, 1])].into_iter().collect::<Sum>()
    );
}

#[test]
fn one_computation_recovers_distinct_unstable_homologies() {
    let computation = CurtisComputation::through_degree(6);
    let sphere_four = computation.homology(4);
    let sphere_five = computation.homology(5);
    let sphere_six = computation.homology(6);

    assert!(sphere_four.class(&word(&[3, 0])).is_some());
    assert!(sphere_four.class(&word(&[2, 1])).is_some());
    assert!(sphere_five.class(&word(&[3, 0])).is_none());
    assert!(sphere_five.class(&word(&[2, 1])).is_some());
    assert!(sphere_four.class(&word(&[3, 1])).is_some());
    assert!(sphere_five.class(&word(&[3, 1])).is_some());
    assert!(sphere_six.class(&word(&[3, 1])).is_none());
}

#[test]
fn composition_uses_the_intermediate_sphere() {
    let computation = CurtisComputation::through_degree(8);

    assert_eq!(
        computation.compose(4, &word(&[0]), &word(&[3])),
        Some([word(&[2, 1])].into_iter().collect())
    );
    assert_eq!(
        computation.compose(4, &word(&[3]), &word(&[0])),
        Some([word(&[3, 0])].into_iter().collect())
    );
}

#[test]
fn multiplication_table_contains_right_h0() {
    let computation = CurtisComputation::through_degree(8);
    let table = computation.unstable_multiplication_table(4, Some(4));
    let section = table
        .sections
        .iter()
        .find(|section| section.target_sphere == 4 && section.middle_sphere == 7)
        .unwrap();
    let row = section
        .rows
        .iter()
        .position(|label| *label == word(&[3]))
        .unwrap();
    let column = section
        .columns
        .iter()
        .position(|label| *label == word(&[0]))
        .unwrap();

    assert_eq!(
        section.cells[row][column],
        Product::Known([word(&[3, 0])].into_iter().collect())
    );
}

#[test]
fn multiplication_restores_pure_h0_powers() {
    let homology = CurtisComputation::through_degree(4).homology(2);

    assert!(homology.class(&word(&[0])).is_some());
    assert!(homology.class(&word(&[0, 0])).is_some());
    assert!(homology.class(&word(&[0, 0, 0])).is_some());
}

#[test]
fn zero_sphere_does_not_restore_pure_h0_powers() {
    let homology = CurtisComputation::through_degree(4).homology(0);

    assert!(homology.class(&word(&[0])).is_none());
    assert!(homology.class(&word(&[0, 0])).is_none());
    assert!(homology.class(&word(&[0, 0, 0])).is_none());
}
