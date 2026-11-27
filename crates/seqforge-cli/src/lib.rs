use anyhow::Context;
use interprocess::local_socket::{GenericFilePath, Stream, ToFsName, prelude::*};
use seqforge_core::{ViewerRequest, ViewerResponse};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

// ── Local verbs ───────────────────────────────────────────────────────────────

/// Melting temperature + GC of an oligo — a pure, local derivation (no running
/// GUI, no file). Reaches the vendored seqfold engine through `seqforge-bio`'s
/// thin `tm`/`gc` surface (`bio → thermo`; `core` never sees thermo). Tm is the
/// nearest-neighbor model (SantaLucia NN + Owczarzy-2008 salt), in °C.
pub fn run_tm(oligo: &str) -> anyhow::Result<()> {
    let tm = seqforge_bio::tm(oligo)
        .map_err(|e| anyhow::anyhow!("cannot compute Tm for {oligo:?}: {}", e.0))?;
    let hairpin = seqforge_bio::hairpin_dg(oligo, seqforge_bio::DEFAULT_FOLD_TEMP_C);
    let dimer = seqforge_bio::self_dimer_dg(oligo, seqforge_bio::DEFAULT_FOLD_TEMP_C);
    let out = serde_json::json!({
        "kind": "oligo_tm",
        "oligo": oligo.to_uppercase(),
        "length": oligo.len(),
        "tm": tm,
        "gc": seqforge_bio::gc(oligo),
        "hairpin_dg": hairpin.ok(),
        "self_dimer_dg": dimer.ok(),
    });
    println!("{}", serde_json::to_string_pretty(&out)?);
    Ok(())
}

// ── Launching the GUI ─────────────────────────────────────────────────────────

use std::ffi::OsString;
use std::path::PathBuf;

/// Name of the GUI executable on this platform.
pub fn gui_exe_name() -> String {
    format!("seqforge-app{}", std::env::consts::EXE_SUFFIX)
}

/// Find the GUI executable, trying in order:
/// 1. `SEQFORGE_APP` (an explicit override);
/// 2. the location the app last recorded for itself (`recorded`);
/// 3. next to this very executable (a build tree, or an unpacked release);
/// 4. anywhere on `PATH`.
///
/// Each argument is a plain value so this is testable without touching the real
/// environment. On failure, returns every place it looked.
pub fn locate_gui(
    override_path: Option<OsString>,
    recorded: Option<PathBuf>,
    exe_dir: Option<PathBuf>,
    path_var: Option<OsString>,
) -> Result<PathBuf, Vec<String>> {
    let name = gui_exe_name();
    let mut tried = Vec::new();
    let mut check = |label: &str, p: PathBuf| -> Option<PathBuf> {
        if p.is_file() {
            Some(p)
        } else {
            tried.push(format!("{label}: {}", p.display()));
            None
        }
    };
    if let Some(p) = override_path.filter(|p| !p.is_empty()) {
        if let Some(found) = check("SEQFORGE_APP", PathBuf::from(p)) {
            return Ok(found);
        }
    }
    if let Some(p) = recorded {
        if let Some(found) = check("recorded location", p) {
            return Ok(found);
        }
    }
    if let Some(dir) = exe_dir {
        if let Some(found) = check("beside seqforge", dir.join(&name)) {
            return Ok(found);
        }
    }
    if let Some(var) = path_var {
        for dir in std::env::split_paths(&var) {
            let p = dir.join(&name);
            if p.is_file() {
                return Ok(p);
            }
        }
        tried.push(format!("{name} on PATH"));
    }
    Err(tried)
}

/// The command that starts the GUI: detached from this terminal (it keeps running
/// after the shell returns and survives it closing), no inherited stdio, and with
/// the parent's session socket removed so a `seqforge gui` typed inside one
/// SeqForge's terminal does not point the new window at the old one.
pub fn gui_command(app: &Path, files: &[PathBuf]) -> std::process::Command {
    let mut cmd = std::process::Command::new(app);
    for f in files {
        // The new process may not share this working directory's meaning; hand it
        // absolute paths.
        cmd.arg(std::path::absolute(f).unwrap_or_else(|_| f.clone()));
    }
    cmd.env_remove("SEQFORGE_SOCKET")
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null());
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const DETACHED_PROCESS: u32 = 0x0000_0008;
        const CREATE_NEW_PROCESS_GROUP: u32 = 0x0000_0200;
        cmd.creation_flags(DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        cmd.process_group(0);
    }
    cmd
}

/// `seqforge gui [FILE...]`: start the GUI in a new window and return at once.
pub fn run_gui(files: &[PathBuf]) -> anyhow::Result<()> {
    for f in files {
        if !f.exists() {
            anyhow::bail!("{}: no such file", f.display());
        }
    }
    let exe_dir = std::env::current_exe()
        .ok()
        .and_then(|e| e.parent().map(Path::to_path_buf));
    let app = locate_gui(
        std::env::var_os("SEQFORGE_APP"),
        seqforge_session::config::recorded_app_path(),
        exe_dir,
        std::env::var_os("PATH"),
    )
    .map_err(|tried| {
        anyhow::anyhow!(
            "could not find the SeqForge app ({}).\n\
             Start it once (or run `seqforge-app --install-cli`) so it records where it \
             lives, or set SEQFORGE_APP to its path.\nLooked in:\n  {}",
            gui_exe_name(),
            tried.join("\n  ")
        )
    })?;
    gui_command(&app, files)
        .spawn()
        .map_err(|e| anyhow::anyhow!("could not start {}: {e}", app.display()))?;
    Ok(())
}

// ── Routing: where does this command's document come from? ────────────────────

/// Where a command's document comes from, and therefore who can run it
/// (ROADMAP decision 27).
///
/// This is what replaced the old two-tier command split. "Needs a GUI" is not a
/// property of the *verb* — every verb is `open a document, do something, maybe
/// write a document` — it is a property of where the document lives. A request
/// naming only file paths can run in this process; one naming a session buffer
/// or the active view has to reach the session that owns it.
#[derive(Debug, PartialEq, Eq)]
pub enum DocSource {
    /// Every input is a path on disk — runnable here, no socket required.
    Paths,
    /// At least one input names live session state (`buffer:<n>`, or an
    /// implicit "the active view"). Must be forwarded.
    Session,
    /// Names no document at all — the enzyme-list and `config-*` verbs (which
    /// read and write files in the user's config directory) and `unpack-fasta`
    /// (a plain file utility). Runnable here. A
    /// running SeqForge sees enzyme lists because it re-reads that file on
    /// demand, and is told to reload after a settings/color change (see
    /// [`dispatch_cmd`]).
    Config,
}

impl DocSource {
    /// Classify a request. Only `Assemble` can currently go either way; every
    /// other `ViewerRequest` variant is view-scoped and therefore `Session`.
    pub fn of(req: &ViewerRequest) -> Self {
        match req {
            // Config verbs: no document, so no socket needed. Only
            // `--from-view` (save what a live view is showing) needs the session.
            ViewerRequest::EnzymeLists
            | ViewerRequest::EnzymeListDelete { .. }
            | ViewerRequest::EnzymeDefault { .. }
            | ViewerRequest::CommonFeatures { .. }
            | ViewerRequest::CommonFeatureAdd { .. }
            | ViewerRequest::CommonFeatureEdit { .. }
            | ViewerRequest::CommonFeatureRemove { .. }
            | ViewerRequest::CommonPrimers { .. }
            | ViewerRequest::CommonPrimerAdd { .. }
            | ViewerRequest::CommonPrimerEdit { .. }
            | ViewerRequest::CommonPrimerRemove { .. }
            | ViewerRequest::FeatureKinds
            | ViewerRequest::FeatureKindSet { .. }
            | ViewerRequest::FeatureKindRemove { .. }
            | ViewerRequest::FeatureKindsReset
            | ViewerRequest::LiabilityRules
            | ViewerRequest::LiabilityRuleSet { .. }
            | ViewerRequest::LiabilityRuleRemove { .. }
            | ViewerRequest::LiabilityRulesReset
            | ViewerRequest::MotifRules
            | ViewerRequest::MotifRuleSet { .. }
            | ViewerRequest::MotifRuleRemove { .. }
            | ViewerRequest::MotifRulesReset
            | ViewerRequest::AntibodyRegionRules
            | ViewerRequest::AntibodyRegionSet { .. }
            | ViewerRequest::AntibodyRegionRemove { .. }
            | ViewerRequest::AntibodyRegionsReset
            | ViewerRequest::ConfigCsvRestore { .. }
            | ViewerRequest::FcMutations
            | ViewerRequest::FcMutationSet { .. }
            | ViewerRequest::FcMutationRemove { .. }
            | ViewerRequest::FcMutationsReset { .. }
            | ViewerRequest::ConstantReferences
            | ViewerRequest::ConstantReferenceSet { .. }
            | ViewerRequest::ConstantReferenceRemove { .. }
            | ViewerRequest::ConstantReferencesReset
            | ViewerRequest::Keybindings
            | ViewerRequest::KeybindingSet { .. }
            | ViewerRequest::KeybindingReset { .. }
            | ViewerRequest::Themes
            | ViewerRequest::ThemeSave { .. }
            | ViewerRequest::ThemeDelete { .. }
            | ViewerRequest::ThemeExport { .. }
            | ViewerRequest::ThemeImport { .. }
            | ViewerRequest::ConfigList { .. }
            | ViewerRequest::ConfigGet { .. }
            | ViewerRequest::ConfigSet { .. }
            | ViewerRequest::ConfigReset { .. }
            | ViewerRequest::ConfigScheme { .. }
            | ViewerRequest::CodonTables { .. }
            | ViewerRequest::UnpackFasta { .. }
            | ViewerRequest::ExportFiles { .. } => DocSource::Config,
            ViewerRequest::EnzymeListSave { from_view, .. } => {
                if *from_view {
                    DocSource::Session
                } else {
                    DocSource::Config
                }
            }
            ViewerRequest::Align { inputs, open, .. } => {
                // No inputs at all means "the open documents"; `--open` shows the
                // result in the running app.
                if *open || inputs.is_empty() || inputs.iter().any(|t| t.starts_with("buffer:")) {
                    DocSource::Session
                } else {
                    DocSource::Paths
                }
            }
            ViewerRequest::AssemblyDesign { parts, build, .. } => {
                // Open documents and `--build` need the running app; files alone do not.
                if *build || parts.iter().any(|t| t.starts_with("buffer:")) {
                    DocSource::Session
                } else {
                    DocSource::Paths
                }
            }
            ViewerRequest::TraceAlign { references, open, .. } => {
                // No reference means "the active document"; `--open` shows the result in the
                // running app.
                if *open || references.is_empty() || references.iter().any(|t| t.starts_with("buffer:")) {
                    DocSource::Session
                } else {
                    DocSource::Paths
                }
            }
            ViewerRequest::Assemble { inputs, .. } => {
                // No inputs at all means "the recipe open in the workbench".
                if inputs.is_empty() || inputs.iter().any(|t| t.starts_with("buffer:")) {
                    DocSource::Session
                } else {
                    DocSource::Paths
                }
            }
            // Every other verb addresses one document, so its `Target` decides.
            // `--in` names a file we can open here; `--view` and the default
            // (the active view) name session state we cannot see.
            other => match other.target() {
                Some(t) if t.is_path() => DocSource::Paths,
                _ => DocSource::Session,
            },
        }
    }
}

/// Resolve a file-targeted request in this process, against a throwaway
/// workspace, and return the response.
///
/// The whole path is three steps because nothing here is new: `open_path` mints
/// the buffer and a view, `core::dispatch` is already session-free (it takes
/// `(&mut View, &Buffer, &mut Annotations, &B, req)`), and the response
/// serializes to the same JSON the socket returns. The workspace — and with it
/// the buffer's undo history — is dropped when the process exits, which is why
/// `undo`/`redo` stay session verbs: there is no previous command to reverse.
///
/// Kept separate from printing so tests can assert that this path — the one
/// that actually resolves a `Target::Path` — agrees with a session addressing
/// the same document by `ViewId`. That is the parity property; comparing two
/// `dispatch` calls cannot express it, because no `dispatch` arm reads its
/// target.
pub fn resolve_on_file(req: ViewerRequest) -> anyhow::Result<ViewerResponse> {
    if !seqforge_session::file_address_observable(&req) {
        anyhow::bail!("{}", seqforge_session::file_write_refused_msg(&req));
    }
    let path = req
        .target()
        .and_then(|t| t.path.clone())
        .ok_or_else(|| anyhow::anyhow!("internal: routed a request with no file target"))?;
    seqforge_session::execute_on_file(&path, req).map_err(|e| anyhow::anyhow!("{e}"))
}

/// Run a file-targeted request in this process and print the response.
fn run_on_file(req: ViewerRequest) -> anyhow::Result<()> {
    let resp = resolve_on_file(req)?;
    println!("{}", serde_json::to_string_pretty(&resp)?);
    Ok(())
}

/// Run a request here if its document is on disk; otherwise forward it to the
/// running SeqForge over the socket.
///
/// One entry point for the whole verb surface — the CLI no longer decides
/// local-vs-remote by which enum a command was declared in.
pub fn dispatch_cmd(req: ViewerRequest) -> anyhow::Result<()> {
    match DocSource::of(&req) {
        DocSource::Paths => match req {
            // Path-only assemble needs no pre-opened document — bins are files.
            req @ (ViewerRequest::Assemble { .. }
            | ViewerRequest::Align { .. }
            | ViewerRequest::TraceAlign { .. }
            | ViewerRequest::AssemblyDesign { .. }) => {
                let mut ws = seqforge_session::Workspace::default();
                let mut host = seqforge_session::NullHost::default();
                let seqforge_session::Executed { response, .. } =
                    seqforge_session::execute_bio(&mut ws, &mut host, req)
                        .map_err(|e| anyhow::anyhow!("{e}"))?;
                println!("{}", serde_json::to_string_pretty(&response)?);
                Ok(())
            }
            req => run_on_file(req),
        },
        DocSource::Config => {
            let changes_files = matches!(
                req,
                ViewerRequest::ConfigSet { .. }
                    | ViewerRequest::ConfigReset { .. }
                    | ViewerRequest::ConfigScheme { .. }
                    | ViewerRequest::FeatureKindSet { .. }
                    | ViewerRequest::FeatureKindRemove { .. }
                    | ViewerRequest::FeatureKindsReset
                    | ViewerRequest::LiabilityRuleSet { .. }
                    | ViewerRequest::LiabilityRuleRemove { .. }
                    | ViewerRequest::LiabilityRulesReset
                    | ViewerRequest::MotifRuleSet { .. }
                    | ViewerRequest::MotifRuleRemove { .. }
                    | ViewerRequest::MotifRulesReset
                    | ViewerRequest::AntibodyRegionSet { .. }
                    | ViewerRequest::AntibodyRegionRemove { .. }
                    | ViewerRequest::AntibodyRegionsReset
                    | ViewerRequest::ConfigCsvRestore { .. }
                    | ViewerRequest::FcMutationSet { .. }
                    | ViewerRequest::FcMutationRemove { .. }
                    | ViewerRequest::FcMutationsReset { .. }
                    | ViewerRequest::KeybindingSet { .. }
                    | ViewerRequest::KeybindingReset { .. }
            | ViewerRequest::ConstantReferences
            | ViewerRequest::ConstantReferenceSet { .. }
            | ViewerRequest::ConstantReferenceRemove { .. }
            | ViewerRequest::ConstantReferencesReset
                    | ViewerRequest::ThemeSave { .. }
                    | ViewerRequest::ThemeDelete { .. }
                    | ViewerRequest::ThemeImport { .. }
            );
            let resp = resolve_config(req)?;
            println!("{}", serde_json::to_string_pretty(&resp)?);
            // Inside SeqForge's own terminal (SEQFORGE_SOCKET is set) the running
            // app should show the change immediately. Best effort and silent: the
            // file is already written, and a stale or absent app is not an error.
            if changes_files && std::env::var_os("SEQFORGE_SOCKET").is_some() {
                let _ = send_viewer_request(ViewerRequest::ConfigReload);
            }
            Ok(())
        }
        DocSource::Session => dispatch_viewer_cmd(req),
    }
}

/// Run a config verb in this process against the user's real `enzymes.toml`.
/// Separate from printing so tests can drive it with their own path.
pub fn resolve_config(req: ViewerRequest) -> anyhow::Result<ViewerResponse> {
    resolve_config_dirs(seqforge_session::config_dir(), seqforge_session::tables::data_dir(), req)
}

/// As [`resolve_config`], against an explicit config directory (`settings.toml`,
/// `themes/`, `enzymes.toml`). What tests and sandboxed runs use.
pub fn resolve_config_in(
    dir: std::path::PathBuf,
    req: ViewerRequest,
) -> anyhow::Result<ViewerResponse> {
    resolve_config_dirs(dir.clone(), dir, req)
}

/// As [`resolve_config`], with the config directory (`settings.toml`, `themes/`, `enzymes.toml`)
/// and the data directory (the settings tables, as CSV) given separately.
pub fn resolve_config_dirs(
    dir: std::path::PathBuf,
    data: std::path::PathBuf,
    req: ViewerRequest,
) -> anyhow::Result<ViewerResponse> {
    let mut ws = seqforge_session::Workspace::default();
    ws.set_enzyme_lists_path(Some(dir.join("enzymes.toml")));
    ws.set_common_features_path(Some(data.join("common_features.csv")));
    ws.set_common_primers_path(Some(data.join("common_primers.csv")));
    ws.set_feature_kinds_path(Some(data.join("feature_kinds.csv")));
    ws.set_data_dir(Some(data));
    ws.set_config_dir(Some(dir));
    let mut host = seqforge_session::NullHost::default();
    seqforge_session::execute_bio(&mut ws, &mut host, req)
        .map(|e| e.response)
        .map_err(|e| anyhow::anyhow!("{e}"))
}

/// As [`resolve_config`], against an explicit `enzymes.toml` location.
pub fn resolve_config_at(
    path: std::path::PathBuf,
    req: ViewerRequest,
) -> anyhow::Result<ViewerResponse> {
    let mut ws = seqforge_session::Workspace::default();
    ws.set_enzyme_lists_path(Some(path));
    let mut host = seqforge_session::NullHost::default();
    seqforge_session::execute_bio(&mut ws, &mut host, req)
        .map(|e| e.response)
        .map_err(|e| anyhow::anyhow!("{e}"))
}

// ── Viewer command socket dispatch ────────────────────────────────────────────

/// Send a `ViewerRequest` to a running SeqForge GUI via the local socket
/// using the JSON-RPC 2.0 wire format.
///
/// Reads `SEQFORGE_SOCKET` from the environment. That value is a filesystem
/// Unix-domain socket path on macOS/Linux, or a named-pipe path
/// (`\\.\pipe\seqforge-<pid>`) on Windows. If unset, the command cannot be
/// delivered and an error is returned.
pub fn dispatch_viewer_cmd(req: ViewerRequest) -> anyhow::Result<()> {
    // Pretty-print the result so agents can consume it.
    if let Some(result) = send_viewer_request(req)? {
        println!("{}", serde_json::to_string_pretty(&result)?);
    }
    Ok(())
}

/// The socket round trip itself: send `req`, return the JSON-RPC `result`
/// (if any). Printing is the caller's business.
fn send_viewer_request(req: ViewerRequest) -> anyhow::Result<Option<serde_json::Value>> {
    let socket_path = std::env::var("SEQFORGE_SOCKET").map_err(|_| {
        anyhow::anyhow!("no SeqForge instance running (SEQFORGE_SOCKET is not set)")
    })?;

    let name = Path::new(&socket_path)
        .as_os_str()
        .to_fs_name::<GenericFilePath>()
        .with_context(|| format!("invalid SEQFORGE_SOCKET value {socket_path}"))?;
    let mut stream = Stream::connect(name)
        .with_context(|| format!("could not connect to SeqForge socket at {socket_path}"))?;

    // Serialize the ViewerRequest as a JSON-RPC 2.0 request.
    // ViewerRequest uses serde tag="method", so we merge method into params.
    let req_value = serde_json::to_value(&req)?;
    let method = req_value
        .get("method")
        .and_then(|v| v.as_str())
        .unwrap_or("unknown")
        .to_owned();
    let mut params = match req_value {
        serde_json::Value::Object(mut m) => {
            m.remove("method");
            serde_json::Value::Object(m)
        }
        _ => serde_json::Value::Null,
    };
    if matches!(params, serde_json::Value::Object(ref m) if m.is_empty()) {
        params = serde_json::Value::Null;
    }

    let rpc = serde_json::json!({
        "jsonrpc": "2.0",
        "id": 1,
        "method": method,
        "params": params,
    });
    let json = serde_json::to_string(&rpc)?;
    stream.write_all(format!("{json}\n").as_bytes())?;
    stream.flush()?;

    // Read and parse the JSON-RPC response.
    let mut response_line = String::new();
    BufReader::new(&stream).read_line(&mut response_line)?;
    let response: serde_json::Value = serde_json::from_str(response_line.trim())
        .context("invalid JSON-RPC response from SeqForge")?;

    if let Some(err) = response.get("error") {
        let msg = err
            .get("message")
            .and_then(|v| v.as_str())
            .unwrap_or("unknown error");
        anyhow::bail!("SeqForge rejected command: {msg}");
    }

    Ok(response.get("result").cloned())
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use seqforge_core::ViewerRequest;

    #[test]
    fn viewer_cmd_fails_without_socket_env() {
        // Safety: test binary is single-threaded by default; no concurrent env reads.
        unsafe { std::env::remove_var("SEQFORGE_SOCKET") };
        let err = super::dispatch_viewer_cmd(ViewerRequest::Close).unwrap_err();
        assert!(err.to_string().contains("SEQFORGE_SOCKET"));
    }
}

#[cfg(test)]
mod gui_tests {
    use super::*;

    fn touch(dir: &Path, name: &str) -> PathBuf {
        std::fs::create_dir_all(dir).unwrap();
        let p = dir.join(name);
        std::fs::write(&p, b"x").unwrap();
        p
    }

    fn sandbox(tag: &str) -> PathBuf {
        let mut d = std::env::temp_dir();
        d.push(format!("seqforge-gui-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn the_gui_is_found_by_override_then_record_then_sibling_then_path() {
        let d = sandbox("locate");
        let name = gui_exe_name();
        let over = touch(&d.join("over"), "mine.exe");
        let rec = touch(&d.join("rec"), &name);
        let sib = touch(&d.join("sib"), &name);
        let on_path = touch(&d.join("path"), &name);
        let path_var = std::env::join_paths([d.join("nowhere"), d.join("path")]).unwrap();

        let locate = |o: Option<&Path>, r: Option<&Path>, s: Option<&Path>, p: bool| {
            locate_gui(
                o.map(|p| p.as_os_str().to_owned()),
                r.map(Path::to_path_buf),
                s.map(Path::to_path_buf),
                p.then(|| path_var.clone()),
            )
        };
        let sib_dir = d.join("sib");
        // Highest priority wins, and each falls through when absent.
        assert_eq!(
            locate(Some(&over), Some(&rec), Some(&sib_dir), true),
            Ok(over)
        );
        assert_eq!(
            locate(None, Some(&rec), Some(&sib_dir), true),
            Ok(rec.clone())
        );
        assert_eq!(locate(None, None, Some(&sib_dir), true), Ok(sib));
        assert_eq!(locate(None, None, None, true), Ok(on_path));

        // A recorded path that no longer exists is skipped, not trusted.
        let gone = d.join("gone").join(&name);
        assert_eq!(
            locate(None, Some(&gone), None, true),
            Ok(touch(&d.join("path"), &name))
        );
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_missing_gui_reports_everywhere_it_looked() {
        let d = sandbox("missing");
        let err = locate_gui(
            Some(d.join("nope.exe").into_os_string()),
            Some(d.join("rec").join("x")),
            Some(d.join("sib")),
            Some(std::env::join_paths([d.join("p")]).unwrap()),
        )
        .unwrap_err();
        let all = err.join("\n");
        for what in [
            "SEQFORGE_APP",
            "recorded location",
            "beside seqforge",
            "on PATH",
        ] {
            assert!(all.contains(what), "should mention {what}: {all}");
        }
    }

    #[test]
    fn the_launch_command_passes_absolute_files_and_detaches_cleanly() {
        let cmd = gui_command(Path::new("seqforge-app"), &[PathBuf::from("plasmid.gb")]);
        let args: Vec<_> = cmd.get_args().collect();
        assert_eq!(args.len(), 1);
        assert!(Path::new(args[0]).is_absolute(), "files are made absolute");
        assert!(args[0].to_string_lossy().ends_with("plasmid.gb"));
        // The parent session's socket must not leak into the new window.
        assert!(
            cmd.get_envs()
                .any(|(k, v)| k == "SEQFORGE_SOCKET" && v.is_none()),
            "SEQFORGE_SOCKET is removed for the child"
        );
    }

    #[test]
    fn gui_refuses_a_file_that_does_not_exist_before_starting_anything() {
        let err = run_gui(&[PathBuf::from("definitely-not-a-real-file.gb")]).unwrap_err();
        assert!(err.to_string().contains("no such file"), "{err}");
    }
}

#[cfg(test)]
mod primer_tests {
    use std::path::PathBuf;

    fn puc19() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../seqforge-bio/tests/fixtures/pUC19.gbk")
    }

    use seqforge_core::{Target, ViewerRequest, ViewerResponse};

    #[test]
    fn primers_list_runs_on_fixture() {
        let resp = super::resolve_on_file(ViewerRequest::ListPrimers {
            target: Target::path(puc19()),
        })
        .expect("fixture projects");
        let ViewerResponse::Primers { count, primers } = resp else {
            panic!("expected Primers, got {resp:?}")
        };
        assert_eq!(count, primers.len(), "envelope count must match the items");
        assert!(count > 0, "the fixture has primers");
    }

    /// A cloning primer must surface its 5' tail. The footprint alone does not
    /// say what the oligo adds, and for a tailed primer the tail *is* the point
    /// — it is what makes the oligo usable as a PCR fragment source.
    #[test]
    fn find_primer_sites_reports_the_tail_separately() {
        // An M13 anneal with an EcoRI site hung off the 5' end.
        let resp = super::resolve_on_file(ViewerRequest::FindPrimerSites {
            oligo: "GAATTCGTAAAACGACGGCCAGT".into(),
            target: Target::path(puc19()),
        })
        .expect("fixture projects");
        let ViewerResponse::PrimerSites {
            oligo,
            count,
            sites,
        } = resp
        else {
            panic!("expected PrimerSites, got {resp:?}")
        };
        assert_eq!(oligo, "GAATTCGTAAAACGACGGCCAGT");
        assert_eq!(count, sites.len());
        let site = sites.first().expect("the M13 site is found");
        assert_eq!(
            site.tail, "GAATTC",
            "the tail is the added restriction site"
        );
        assert_eq!(site.tail_len, 6);
        assert_eq!(
            site.span.len,
            "GTAAAACGACGGCCAGT".len(),
            "the footprint is the annealed region, not the whole oligo"
        );
        assert!(site.anneal_tm.is_some(), "a clean anneal has a Tm");
    }

    /// `info` against a file reports the document, not the process.
    #[test]
    fn info_projects_the_document() {
        let resp = super::resolve_on_file(ViewerRequest::Info {
            input: None,
            target: Target::path(puc19()),
        })
        .expect("fixture projects");
        let ViewerResponse::DocumentInfo {
            length,
            topology,
            path,
            ..
        } = resp
        else {
            panic!("expected DocumentInfo, got {resp:?}")
        };
        assert_eq!(length, 2686, "pUC19");
        assert_eq!(topology, "circular");
        assert!(path.is_some(), "a file-targeted read knows its path");
    }
}

#[cfg(test)]
mod routing_tests {
    use super::DocSource;
    use seqforge_core::{Target, ViewerRequest};

    fn assemble(inputs: &[&str]) -> ViewerRequest {
        ViewerRequest::Assemble {
            inputs: inputs.iter().map(|s| s.to_string()).collect(),
            method: "ligate".into(),
            topology: "circular".into(),
            enzymes: None,
            expand: "all-to-all".into(),
            emit_recipe: None,
            dry_run: false,
            fidelity_dataset: None,
            fidelity_matrix: false,
            out: None,
            format: "genbank".into(),
            name_template: None,
            combos: None,
            origin: None,
        }
    }

    /// The rule that replaced the two-tier command split: routing follows the
    /// document, not the verb (ROADMAP decision 27).
    #[test]
    fn path_inputs_run_locally() {
        assert_eq!(
            DocSource::of(&assemble(&["a.gb", "parts/*.gb@BsaI..BsaI"])),
            DocSource::Paths,
            "nothing here needs a session, so no socket is required"
        );
    }

    #[test]
    fn a_buffer_input_needs_the_session_that_owns_it() {
        assert_eq!(
            DocSource::of(&assemble(&["a.gb", "buffer:3@BsaI..BsaI"])),
            DocSource::Session,
            "one live source is enough to make the whole request session-bound"
        );
    }

    #[test]
    fn no_inputs_means_the_open_workbench_recipe() {
        assert_eq!(DocSource::of(&assemble(&[])), DocSource::Session);
    }

    #[test]
    fn enzyme_list_verbs_run_locally_except_save_from_view() {
        use seqforge_core::Target;
        for req in [
            ViewerRequest::EnzymeLists,
            ViewerRequest::EnzymeListDelete { name: "x".into() },
            ViewerRequest::EnzymeDefault {
                name: Some("unique".into()),
                clear: false,
            },
        ] {
            assert_eq!(DocSource::of(&req), DocSource::Config, "{req:?}");
        }
        let save = |from_view| ViewerRequest::EnzymeListSave {
            name: "x".into(),
            enzymes: vec!["EcoRI".into()],
            from_view,
            target: Target::active(),
        };
        assert_eq!(DocSource::of(&save(false)), DocSource::Config);
        assert_eq!(
            DocSource::of(&save(true)),
            DocSource::Session,
            "--from-view needs the live view"
        );
    }

    #[test]
    fn config_verbs_round_trip_through_a_real_file() {
        use seqforge_core::Target;
        let mut path = std::env::temp_dir();
        path.push(format!("seqforge-cli-enzymes-{}.toml", std::process::id()));
        let _ = std::fs::remove_file(&path);

        let go = |req| super::resolve_config_at(path.clone(), req).unwrap();
        let seqforge_core::ViewerResponse::EnzymeLists { lists, default } =
            go(ViewerRequest::EnzymeListSave {
                name: "Mine".into(),
                enzymes: vec!["ecori".into(), "BamHI".into()],
                from_view: false,
                target: Target::active(),
            })
        else {
            panic!("expected EnzymeLists")
        };
        assert_eq!(lists.len(), 1);
        assert_eq!(lists[0].enzymes, vec!["EcoRI", "BamHI"]);
        assert_eq!(default, None);

        let seqforge_core::ViewerResponse::EnzymeLists { default, .. } =
            go(ViewerRequest::EnzymeDefault {
                name: Some("mine".into()),
                clear: false,
            })
        else {
            panic!("expected EnzymeLists")
        };
        assert_eq!(default.as_deref(), Some("Mine"));

        // A bad name is a clear error and changes nothing.
        let err = super::resolve_config_at(
            path.clone(),
            ViewerRequest::EnzymeListSave {
                name: "Bad".into(),
                enzymes: vec!["Nope".into()],
                from_view: false,
                target: Target::active(),
            },
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("Nope"), "{err}");
        let seqforge_core::ViewerResponse::EnzymeLists { lists, .. } =
            go(ViewerRequest::EnzymeLists)
        else {
            panic!("expected EnzymeLists")
        };
        assert_eq!(lists.len(), 1);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn common_feature_verbs_run_locally_and_detect_follows_its_target() {
        use seqforge_core::Target;
        for req in [
            ViewerRequest::CommonFeatures {
                query: None,
                kind: None,
                full: false,
            },
            ViewerRequest::CommonFeatureAdd {
                name: "X".into(),
                sequence: "GATTACAGATTACA".into(),
                kind: "promoter".into(),
                note: String::new(),
                coding: false,
            },
            ViewerRequest::CommonFeatureRemove { name: "X".into() },
        ] {
            assert_eq!(DocSource::of(&req), DocSource::Config, "{req:?}");
        }
        let detect = |target| ViewerRequest::DetectFeatures {
            min_identity: 0.9,
            min_protein_identity: 0.95,
            kind: Vec::new(),
            all: false,
            add: false,
            only: Vec::new(),
            include_annotated: false,
            input: None,
            target,
        };
        assert_eq!(
            DocSource::of(&detect(Target::path("x.gb"))),
            DocSource::Paths
        );
        assert_eq!(DocSource::of(&detect(Target::active())), DocSource::Session);
    }

    #[test]
    fn common_features_round_trip_through_the_config_dir_and_detect_on_a_file() {
        use seqforge_core::{Target, ViewerResponse};
        let dir = std::env::temp_dir().join(format!("seqforge-cli-cf-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let go = |req| super::resolve_config_in(dir.clone(), req).unwrap();

        // The library is browsable with nothing configured.
        let ViewerResponse::CommonFeatures { count, .. } = go(ViewerRequest::CommonFeatures {
            query: Some("promoter".into()),
            kind: Some("promoter".into()),
            full: false,
        }) else {
            panic!("expected CommonFeatures")
        };
        assert!(count > 20);

        // An added entry lands in `common_features.csv` and is browsable.
        go(ViewerRequest::CommonFeatureAdd {
            name: "Lab Tag".into(),
            sequence: "GAATTCGAATTCGGATCC".into(),
            kind: "misc_feature".into(),
            note: "Lab tag.".into(),
            coding: true,
        });
        assert!(dir.join("common_features.csv").exists());
        let ViewerResponse::CommonFeatures { features, .. } = go(ViewerRequest::CommonFeatures {
            query: Some("lab tag".into()),
            kind: None,
            full: true,
        }) else {
            panic!("expected CommonFeatures")
        };
        assert_eq!(features.len(), 1);
        assert_eq!(features[0].translation, "EFEFGS");
        assert!(features[0].coding);

        // Detection on a file works through the same code path as the GUI's.
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/pUC19.gbk");
        let ViewerResponse::DetectedFeatures { hits, .. } =
            super::resolve_on_file(ViewerRequest::DetectFeatures {
                min_identity: 0.9,
                min_protein_identity: 0.95,
                kind: Vec::new(),
                all: false,
                add: false,
                only: Vec::new(),
                include_annotated: false,
                input: None,
                target: Target::path(&fixture),
            })
            .unwrap()
        else {
            panic!("expected DetectedFeatures")
        };
        assert!(hits.iter().any(|h| h.name == "AmpR"), "{hits:?}");
        assert!(
            hits.iter()
                .any(|h| h.name == "AmpR" && h.annotated.is_some()),
            "pUC19 already annotates its bla gene"
        );

        // `--add` against a file is refused (nothing would keep the result).
        let err = super::resolve_on_file(ViewerRequest::DetectFeatures {
            min_identity: 0.9,
            min_protein_identity: 0.95,
            kind: Vec::new(),
            all: false,
            add: true,
            only: Vec::new(),
            include_annotated: false,
            input: None,
            target: Target::path(&fixture),
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("detect-features --add"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn config_verbs_run_locally_and_only_reload_needs_the_app() {
        for req in [
            ViewerRequest::ConfigList {
                settings: false,
                colors: false,
                theme: None,
            },
            ViewerRequest::ConfigGet {
                key: "theme".into(),
                theme: None,
            },
            ViewerRequest::ConfigSet {
                key: "theme".into(),
                value: "default-light".into(),
                theme: None,
            },
            ViewerRequest::ConfigReset {
                key: "theme".into(),
                theme: None,
            },
            ViewerRequest::ConfigScheme {
                name: "sanger".into(),
                theme: None,
            },
        ] {
            assert_eq!(DocSource::of(&req), DocSource::Config, "{req:?}");
        }
        assert_eq!(
            DocSource::of(&ViewerRequest::ConfigReload),
            DocSource::Session,
            "reload refreshes a running app"
        );
    }

    #[test]
    fn config_verbs_round_trip_through_a_real_directory() {
        use seqforge_core::ViewerResponse;
        let mut dir = std::env::temp_dir();
        dir.push(format!("seqforge-cli-config-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let go = |req| super::resolve_config_in(dir.clone(), req).unwrap();
        let entries = |r: ViewerResponse| match r {
            ViewerResponse::Config { entries } => entries,
            other => panic!("expected Config, got {other:?}"),
        };

        let e = entries(go(ViewerRequest::ConfigSet {
            key: "font.sequence_size".into(),
            value: "16".into(),
            theme: None,
        }));
        assert_eq!(e[0].value.as_deref(), Some("16"));
        assert!(!e[0].is_default);

        let e = entries(go(ViewerRequest::ConfigSet {
            key: "colors.ui.cut_hover".into(),
            value: "#ff0000".into(),
            theme: None,
        }));
        assert_eq!(e[0].value.as_deref(), Some("#FF0000"));

        let all = entries(go(ViewerRequest::ConfigList {
            settings: false,
            colors: false,
            theme: None,
        }));
        assert!(
            all.iter()
                .any(|e| e.key == "font.sequence_size" && !e.is_default)
        );
        assert!(
            all.iter()
                .any(|e| e.key == "colors.ui.cut_hover" && !e.is_default)
        );

        let e = entries(go(ViewerRequest::ConfigReset {
            key: "font.sequence_size".into(),
            theme: None,
        }));
        assert!(e[0].is_default);

        // A bad value is a clear error naming the problem.
        let err = super::resolve_config_in(
            dir.clone(),
            ViewerRequest::ConfigSet {
                key: "colors.bases.A".into(),
                value: "blue-ish".into(),
                theme: None,
            },
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("not a color"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn export_files_runs_locally_one_file_or_one_each() {
        use seqforge_core::ViewerResponse;
        let dir = std::env::temp_dir().join(format!("seqforge-cli-export-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let a = dir.join("a.fasta");
        let b = dir.join("b.fasta");
        std::fs::write(&a, ">alpha
ACGTACGT
").unwrap();
        std::fs::write(&b, ">beta
GGCCGGCC
").unwrap();
        let req = |to: &str, format: Option<&str>, combine: bool| ViewerRequest::ExportFiles {
            paths: vec![a.clone(), b.clone()],
            to: dir.join(to),
            format: format.map(String::from),
            combine,
            overwrite: false,
        };
        assert_eq!(DocSource::of(&req("x", None, true)), DocSource::Config);
        let go = |r| match super::resolve_config_in(dir.join("cfg"), r).unwrap() {
            ViewerResponse::Exported { written, records, .. } => (written, records),
            other => panic!("expected Exported, got {other:?}"),
        };
        let (w, n) = go(req("both.fasta", None, true));
        assert_eq!((w.len(), n), (1, 2));
        assert_eq!(std::fs::read_to_string(dir.join("both.fasta")).unwrap(), ">alpha
ACGTACGT
>beta
GGCCGGCC
");
        let (w, _) = go(req("each", Some("genbank"), false));
        assert_eq!(w.len(), 2);
        assert!(dir.join("each").join("alpha.gb").is_file() && dir.join("each").join("beta.gb").is_file());
        assert!(super::resolve_config_in(dir.join("cfg"), req("both.fasta", None, true)).is_err(), "a combined file is not replaced");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn config_csv_restore_rewrites_one_table_from_code() {
        use seqforge_core::ViewerResponse;
        let dir = std::env::temp_dir().join(format!("seqforge-cli-restore-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let req = |table: &str| ViewerRequest::ConfigCsvRestore { table: table.into() };
        let file = dir.join("motif_rules.csv");
        std::fs::write(&file, "id,class,motif,note
only,Mine,WG,x
").unwrap();
        let r = super::resolve_config_in(dir.clone(), req("Motif rules")).unwrap();
        let ViewerResponse::ConfigCsvRestored { table, path } = r else { panic!("{r:?}") };
        assert_eq!(table, "Motif rules");
        assert_eq!(std::path::PathBuf::from(path), file);
        let text = std::fs::read_to_string(&file).unwrap();
        assert!(text.lines().count() > 2 && !text.contains("only,Mine"), "{text}");
        assert!(super::resolve_config_in(dir.clone(), req("nonsense")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn unpack_fasta_runs_locally_and_splits_a_real_file() {
        use seqforge_core::ViewerResponse;
        let mut dir = std::env::temp_dir();
        dir.push(format!("seqforge-cli-unpack-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let src = dir.join("multi.fa");
        std::fs::write(&src, ">one\nACGT\n>two desc\nGGCC\n").unwrap();

        let req =
            |out: Option<std::path::PathBuf>, folder: Option<&str>| ViewerRequest::UnpackFasta {
                input: src.clone(),
                out,
                folder: folder.map(String::from),
            };
        assert_eq!(DocSource::of(&req(None, None)), DocSource::Config);
        let go = |r| match super::resolve_config_in(dir.join("cfg"), r).unwrap() {
            ViewerResponse::Unpacked {
                count, files, dir, ..
            } => (count, files, std::path::PathBuf::from(dir)),
            other => panic!("expected Unpacked, got {other:?}"),
        };

        // Default: a subfolder named for the file, beside the file.
        let (count, files, d) = go(req(None, None));
        assert_eq!(count, 2);
        assert_eq!(
            files,
            ["one.fasta", "two desc.fasta"],
            "named from the headers"
        );
        assert_eq!(d, dir.join("multi"));
        assert!(d.join("one.fasta").is_file() && d.join("two desc.fasta").is_file());

        // `--out` moves the location; `--folder` renames the subfolder.
        let (_, _, d) = go(req(Some(dir.join("elsewhere")), None));
        assert_eq!(d, dir.join("elsewhere").join("multi"));
        let (_, _, d) = go(req(None, Some("mine")));
        assert_eq!(d, dir.join("mine"));

        // A repeat adds to the same folder without clobbering.
        let (count, files, d) = go(req(None, None));
        assert_eq!(d, dir.join("multi"));
        assert_eq!(count, 2);
        assert!(!files.contains(&"one.fasta".to_string()), "the earlier file is not overwritten");

        // A non-FASTA file errors clearly.
        std::fs::write(dir.join("notfasta.fa"), "hello\n").unwrap();
        let err = super::resolve_config_in(
            dir.join("cfg"),
            ViewerRequest::UnpackFasta {
                input: dir.join("notfasta.fa"),
                out: None,
                folder: None,
            },
        )
        .unwrap_err()
        .to_string();
        assert!(err.to_lowercase().contains("fasta"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn view_scoped_verbs_are_always_session_bound() {
        assert_eq!(
            DocSource::of(&ViewerRequest::GoTo {
                position: 10,
                target: Target::active()
            }),
            DocSource::Session
        );
    }
}

/// The parity property the document target actually buys: **the two resolution
/// layers reach the same document**.
///
/// `resolve_on_file` opens a throwaway workspace from a `Target::Path`; a
/// session already holds the document and addresses it by `ViewId`. Those are
/// different code paths — `DocSource::of` routing, `open_path`, and the GUI's
/// `resolve_path_target` all sit between a request and its buffer — and they
/// are where a drift like the `digest` methylation bug would reappear.
///
/// This cannot be written inside `seqforge-session`: `dispatch` ignores the
/// target it is given, so comparing two `dispatch` calls compares nothing.
#[cfg(test)]
mod target_parity_tests {
    use seqforge_core::{Target, ViewerRequest, ViewerResponse};

    fn fixture() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/pUC19.gbk")
    }

    /// Resolve `req` both ways and return the two responses as JSON.
    ///
    /// `by_path` goes through the real CLI local runner. `by_view` stands in for
    /// a running session: the document is already open, and the request names it
    /// by id.
    fn both_layers(mut req: ViewerRequest) -> (String, String) {
        let path = fixture();

        *req.target_mut().expect("verb carries a target") = Target::path(&path);
        let by_path = super::resolve_on_file(req.clone()).expect("file target resolves");

        let bio = seqforge_session::Bio;
        let mut ws = seqforge_session::Workspace::default();
        let vid = ws.open_path(&path, &bio).expect("fixture opens");
        *req.target_mut().unwrap() = Target::view(vid);
        let mut host = seqforge_session::NullHost::default();
        let seqforge_session::Executed {
            response: by_view, ..
        } = seqforge_session::execute(&mut ws, &mut host, &bio, req)
            .expect("view-targeted execute succeeds");

        (json(&by_path), json(&by_view))
    }

    fn json(r: &ViewerResponse) -> String {
        serde_json::to_string(r).unwrap()
    }

    #[test]
    fn list_features_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::ListFeatures {
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(a.contains("\"kind\":\"features\""), "{a}");
    }

    #[test]
    fn find_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Find {
            pattern: "GAATTC".into(),
            mismatches: 0,
            target: Target::active(),
        });
        assert_eq!(a, b);
        // A fixture with no hits would make this vacuous.
        assert!(!a.contains("\"count\":0"), "fixture must have a hit: {a}");
    }

    /// The enzyme chain is where the methylation drift lived: query resolution,
    /// scan, and methylation verdicts all have to survive both layers.
    #[test]
    fn enzymes_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Enzymes {
            query: "unique".into(),
            op: Default::default(),
            dam: true,
            dcm: true,
            cpg: false,
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(!a.contains("\"count\":0"), "fixture must cut: {a}");
    }

    /// Methylation is a *parameter* on both layers now, not a hardcoded default
    /// on one of them. Flipping it must move both answers, together — the
    /// regression test for the drift decision 27 describes.
    #[test]
    fn methylation_is_honoured_by_both_resolution_layers() {
        let on = |dam| ViewerRequest::Enzymes {
            query: "all".into(),
            op: Default::default(),
            dam,
            dcm: true,
            cpg: false,
            target: Target::active(),
        };
        let (dam_on_path, dam_on_view) = both_layers(on(true));
        let (dam_off_path, dam_off_view) = both_layers(on(false));

        assert_eq!(dam_on_path, dam_on_view);
        assert_eq!(dam_off_path, dam_off_view);
        assert_ne!(
            dam_on_path, dam_off_path,
            "Dam must change the verdicts, or this test proves nothing"
        );
    }

    /// The verbs folded in from the CLI-local tier. Before, these could only
    /// name a file, so "the same request against the active document" had no
    /// expression and this test could not be written.
    #[test]
    fn info_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Info {
            input: None,
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(a.contains("\"kind\":\"document_info\""), "{a}");
    }

    #[test]
    fn translate_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Translate {
            start: Some(0),
            end: Some(30),
            strand: "+".into(),
            frame: 1,
            through_stop: false,
            input: None,
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(a.contains("\"protein\""), "{a}");
    }

    #[test]
    fn orfs_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Orfs {
            min_aa: 30,
            stop_to_stop: false,
            forward_only: false,
            input: None,
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(!a.contains("\"count\":0"), "the fixture has ORFs: {a}");
    }

    #[test]
    fn find_primer_sites_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::FindPrimerSites {
            oligo: "GAATTCGTAAAACGACGGCCAGT".into(),
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(a.contains("\"tail\":\"GAATTC\""), "{a}");
    }

    /// `digest` was the one verb declared twice — a CLI-local command and a
    /// session command sharing a name via `#[command(skip)]`, taking their
    /// enzymes differently. One verb now, so the two faces can be compared.
    #[test]
    fn digest_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::Digest {
            enzymes: vec!["EcoRI".into(), "BamHI".into()],
            circular: false,
            input: None,
            target: Target::active(),
        });
        assert_eq!(a, b);
        assert!(a.contains("\"kind\":\"fragments\""), "{a}");
    }

    /// `--circular` is expressible on both faces now. It used to be CLI-only,
    /// so the socket could not ask the question at all.
    #[test]
    fn the_circular_override_is_honoured_by_both_layers() {
        let cut = |circular| ViewerRequest::Digest {
            enzymes: vec!["EcoRI".into()],
            circular,
            input: None,
            target: Target::active(),
        };
        let (lin_path, lin_view) = both_layers(cut(false));
        let (circ_path, circ_view) = both_layers(cut(true));
        assert_eq!(lin_path, lin_view);
        assert_eq!(circ_path, circ_view);
    }

    #[test]
    fn list_primers_agrees_across_resolution_layers() {
        let (a, b) = both_layers(ViewerRequest::ListPrimers {
            target: Target::active(),
        });
        assert_eq!(a, b);
    }

    /// A write verb routed to a file must fail cleanly rather than half-apply.
    #[test]
    fn a_write_verb_against_a_file_is_refused() {
        let err = super::resolve_on_file(ViewerRequest::Insert {
            pos: 0,
            bases: "ATGC".into(),
            target: Target::path(fixture()),
        })
        .expect_err("writing through a file target is not implemented");
        assert!(
            err.to_string().contains("session") || err.to_string().contains("live"),
            "{err}"
        );
    }

    #[test]
    fn pcr_against_a_file_is_refused() {
        let err = super::resolve_on_file(ViewerRequest::Pcr {
            fwd: seqforge_core::PrimerId(1),
            rev: seqforge_core::PrimerId(2),
            name: None,
            target: Target::path(fixture()),
        })
        .expect_err("pcr against a file needs a session");
        assert!(
            err.to_string().contains("pcr") || err.to_string().contains("session"),
            "{err}"
        );
    }

    #[test]
    fn assemble_dry_run_returns_typed_response() {
        let path = fixture();
        let token = format!("{}@EcoRI..EcoRI", path.display());
        let mut ws = seqforge_session::Workspace::default();
        let mut host = seqforge_session::NullHost::default();
        let seqforge_session::Executed {
            response, opened, ..
        } = seqforge_session::execute_bio(
            &mut ws,
            &mut host,
            ViewerRequest::Assemble {
                inputs: vec![token],
                method: "ligate".into(),
                topology: "circular".into(),
                enzymes: None,
                expand: "all-to-all".into(),
                emit_recipe: None,
                dry_run: true,
                fidelity_dataset: None,
                fidelity_matrix: false,
                out: None,
                format: "genbank".into(),
                name_template: None,
                combos: None,
                origin: None,
            },
        )
        .expect("dry-run runs");
        assert!(opened.is_empty(), "dry-run must not open product views");
        assert!(
            matches!(response, ViewerResponse::AssemblyDryRun { .. }),
            "{response:?}"
        );
    }
}
