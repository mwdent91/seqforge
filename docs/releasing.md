# Releasing SeqForge

A release is a Windows installer and a portable zip on the repository's **Releases** page. Users
download the installer from there with no Rust or git needed, and the app tells them when a newer
release is out.

## Cutting a release

1. Bump `version` in [crates/seqforge-app/Cargo.toml](../crates/seqforge-app/Cargo.toml) (for example `0.3.0`), run `cargo build` so
   `Cargo.lock` follows, and commit.
2. Tag that commit and push the tag:

   ```powershell
   git tag v0.3.0
   git push origin v0.3.0
   ```

3. The **Release** workflow ([.github/workflows/release.yml](../.github/workflows/release.yml)) builds on GitHub (about 10–15 minutes) and
   publishes a release named `SeqForge 0.3.0` with:
   - `SeqForge-0.3.0-setup.exe`: the installer
   - `SeqForge-0.3.0-windows-x64-portable.zip`: the same two programs, to unzip and run

   Release notes are generated from the commits since the previous tag; edit them on the release
   page afterwards if you like.

The workflow stops if the tag doesn't match the version in `Cargo.toml`, so a release can't claim
the wrong version.

To try the build without publishing anything, run the workflow by hand: **Actions → Release →
Run workflow**. The installer and zip are attached to that run as a downloadable artifact.

## What the installer does

- Installs per user into `%LOCALAPPDATA%\Programs\SeqForge`, with no administrator rights needed.
  (The app keeps its editable tables in a `data` folder beside the program, so it must be
  somewhere the user can write.)
- Adds a Start menu entry, and a desktop shortcut if the user ticks the box.
- Installs `seqforge-app.exe` and the `seqforge.exe` command-line tool. **Tools → Install
  'seqforge' CLI to PATH** in the app puts the CLI on PATH.
- Upgrading: run the newer installer. It replaces the programs and keeps the `data` folder and
  settings. Uninstalling (Settings → Apps) keeps them too.

The installer is not code-signed, so Windows SmartScreen may say "Windows protected your PC" the
first time: **More info → Run anyway**.

## Update notifications

Release builds check `https://api.github.com/repos/<owner>/<repo>/releases/latest` on startup.
`<owner>/<repo>` is the repository the release was built in, set at compile time through
`SEQFORGE_UPDATE_REPO`. When a newer version is out, a notice appears and
**Help → Download SeqForge X…** opens its release page. **Help → Check for Updates…** checks on
demand. Builds made with plain `cargo build` don't check.

Drafts and pre-releases (marked as such on GitHub) are not offered.
