use lambda_algebra::basis;

#[test]
#[should_panic(expected = "degree exceeds u8 word-entry limit 256")]
fn basis_rejects_degrees_that_need_wider_entries() {
    basis(257);
}
