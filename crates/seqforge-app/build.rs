//! Gives the Windows executable its icon (`assets/icon.ico`): the file icon in Explorer and the
//! Start menu. The window's own icon is set at run time (`main.rs`). Other platforms do nothing.

fn main() {
    println!("cargo:rerun-if-changed=assets/icon.ico");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        #[cfg(windows)]
        {
            let mut res = winresource::WindowsResource::new();
            res.set_icon("assets/icon.ico");
            // A missing resource compiler must not stop the build: the app still runs, with the
            // window icon set at run time.
            if let Err(e) = res.compile() {
                println!("cargo:warning=could not embed the Windows icon: {e}");
            }
        }
    }
}
