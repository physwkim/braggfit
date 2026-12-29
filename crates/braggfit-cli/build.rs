//! Windows gives the main thread 1 MiB of stack, of which a debug build needs more than 2.

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var("CARGO_CFG_TARGET_ENV").is_ok_and(|own| own == "msvc") {
        println!("cargo:rustc-link-arg-bins=/STACK:8388608");
    }
}
