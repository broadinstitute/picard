//! The startup hook in lib.rs reaches a binary that links the crate as the tools do, and mimalloc
//! reads back every option it sets.

#[cfg(not(feature = "system-allocator"))]
#[test]
fn every_mimalloc_option_is_set_before_main() {
    for (option, value) in picard_analysis::MIMALLOC_OPTIONS {
        // SAFETY: a plain C getter.
        assert_eq!(
            unsafe { libmimalloc_sys::mi_option_get(option) },
            value,
            "mi_option_t {option}"
        );
    }
}
