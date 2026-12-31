<img src="images/icon.svg" width="96" alt="Bitmend icon">

# Bitmend

Repairs damaged photos, videos, music, PDFs, ZIPs, Office files and more. You don't need a healthy copy.

**[Open the website](https://1five1.github.io/bitmend/)** and drop your files in. Nothing to install, and your files never leave your device.

![Ten kinds of file before and after: JPG, progressive JPG, PNG, PDF, ZIP, Word, 7z, GZIP, FLAC and Opus. Each was broken by one or two flipped bits, and every byte was restored](images/examples.png)

Made-up files, each broken by 1 or 2 flipped bits, and each repaired exactly.

- **Your original is never changed.** You get a repaired copy beside it.
- **It tells you the truth:** what was fixed, what is lost, and why.
- <img src="images/icons/rust.svg" width="18" alt=""> **Written in Rust,** so it's fast. Most repairs take a few seconds or less.

## What it repairs

| Kind of file | One flipped bit, fixed | With bigger damage |
|---|---|---|
| <img src="images/icons/photo.svg" width="18" alt=""> **JPG** | 96% look right, 52% exact | Fills or skips lost pieces, and rebuilds a broken start |
| <img src="images/icons/photo.svg" width="18" alt=""> **JPG that loads blurry first** | 100% look right, 19% exact | Keeps what can still be read |
| <img src="images/icons/photo.svg" width="18" alt=""> **PNG** | 100% | Often fixes several flipped bits |
| <img src="images/icons/photo.svg" width="18" alt=""> **Camera RAW** | not visible | Repairs a broken start, or saves the big JPG inside |
| <img src="images/icons/photo.svg" width="18" alt=""> **HEIC (iPhone photos)** | 84% | Keeps every good tile of the photo, and fills the lost ones plainly |
| <img src="images/icons/photo.svg" width="18" alt=""> **WebP** | 71% look right, 48% exact | Keeps the good part of a cut-off or damaged picture |
| <img src="images/icons/photo.svg" width="18" alt=""> **AVIF, GIF** | not visible | Opens a cut-off picture again |
| <img src="images/icons/photo.svg" width="18" alt=""> **TIFF, BMP** | in the header, and in compressed ones | Keeps the good strips |
| <img src="images/icons/photo.svg" width="18" alt=""> **Photoshop (PSD, PSB)** | in the list of layers | Opens again with every layer that's left |
| <img src="images/icons/photo.svg" width="18" alt=""> **JPEG XL** | in its start | Tells you how much of a cut-off one is left |
| <img src="images/icons/photo.svg" width="18" alt=""> **SVG, XML, JSON** | when it stops the file from opening | Opens again without the damaged spot |
| <img src="images/icons/zip.svg" width="18" alt=""> <img src="images/icons/word.svg" width="18" alt=""> <img src="images/icons/excel.svg" width="18" alt=""> <img src="images/icons/powerpoint.svg" width="18" alt=""> **ZIP, Word, Excel, PowerPoint, EPUB** | 100% | Saves every file inside, and the good half of a broken one |
| <img src="images/icons/zip.svg" width="18" alt=""> **GZIP, XZ** | 98 to 100% | XZ: saves the parts that are still whole |
| <img src="images/icons/zip.svg" width="18" alt=""> **7z** | 83% | Saves every file inside that's still whole |
| <img src="images/icons/zip.svg" width="18" alt=""> **BZ2** | 98% | Saves the parts that are still whole |
| <img src="images/icons/zip.svg" width="18" alt=""> **Zstandard, LZ4** | over 90% if it has a checksum | Keeps the first part, up to the damage |
| <img src="images/icons/zip.svg" width="18" alt=""> **Git files** | 99% | Tells you which one to replace |
| <img src="images/icons/sound.svg" width="18" alt=""> **FLAC, OGG, Opus** | 95 to 100% | Tells you it's damaged |
| <img src="images/icons/sound.svg" width="18" alt=""> **WAV, AIFF** | in the header | Finishes a recording that stopped too early |
| <img src="images/icons/video.svg" width="18" alt=""> **AVI** | in the list of pictures | Makes a new list, and cuts out broken pieces |
| <img src="images/icons/word.svg" width="18" alt=""> **Old Word, Excel, PowerPoint** | in the list of pieces | Opens what's left again |
| <img src="images/icons/sound.svg" width="18" alt=""> **MP3** | not visible | Cuts out the broken part so the rest plays |
| <img src="images/icons/video.svg" width="18" alt=""> **MKV, WebM** | 100% if it has checksums | Rebuilds a wiped start, and cuts out broken pieces |
| <img src="images/icons/video.svg" width="18" alt=""> **MP4, MOV, M4A** | not visible | Finishes a cut-off recording, with a working video from the same camera |
| <img src="images/icons/pdf.svg" width="18" alt=""> **PDF** | 95% in its packed parts, photos inside like JPG | Rebuilds a lost list of contents |
| <img src="images/icons/minecraft.svg" width="18" alt=""> **Minecraft worlds** | 100% in the chunks | Takes out ruined chunks so the world loads |
| <img src="images/icons/zip.svg" width="18" alt=""> **RAR** | small ones | Saves what's inside as a ZIP |
| <img src="images/icons/sqlite.svg" width="18" alt=""> **SQLite, TAR** | only some parts | Finds damage, and fixes a few small kinds |

**Not visible:** these files have no checksum, so nothing in them says that one bit is wrong. It's usually a tiny click, a few wrong dots, a wrong letter, or a glitch of less than a second in a video. [Protect them](#more-it-can-do) and even that can be put back.

These numbers are from small test files. In a 2 MB ZIP, 96% were fixed within a minute and a half. A very big one can take hours, because it tries every bit, and you can stop it any time.

**Sent as text by mistake?** Some old ways of sending files (like FTP in text mode) change bytes all over a file. That can be undone too.

**Big files:** ZIPs of any size and videos over 512 MB work in the downloaded program.

**Healthy files stay as they are:** 1,133 of 1,133 in the last check.

## What the answers mean

| Answer | What it means |
|---|---|
| fine | Nothing wrong was found. |
| perfect | Every byte is back, and the file itself proves it. |
| full | Everything is back and nothing is made up, but a file like a photo can't prove it. |
| patched | It works again, but a missing piece is filled in and not real. |
| partly | What you see is real. The rest is gone. |
| best guess | It already opened. You decide if the repair looks better. |
| not fixed | Damaged, and no safe repair was found. |

**Look at a photo yourself before you throw the broken one away.**

## More it can do

The website does all of these too, except your own kinds of file.

| What | Command |
|---|---|
| Use other damaged copies of the same file | `bitmend photo.jpg --with copy2.jpg copy3.jpg` |
| Borrow the start from a good photo or video by the same camera | `bitmend clip.mp4 --with working-clip.mp4` |
| Protect a folder, so it can be repaired exactly later | `bitmend protect Pictures` |
| Get photos and videos off a copy of a broken memory card | `bitmend rescue card.img` |
| Remove the place, camera and date from a photo | `bitmend strip photo.jpg` |
| Repair a ZIP with a password | `bitmend locked.zip --ask` |
| Repair [your own kind of file](skills/bitmend/SKILL.md#a-kind-of-file-it-doesnt-know), like a game save | `bitmend game.sav --rule save.rule` |

## Keep the website on your computer (works offline)

**The most private way:** save the website once, and it works without internet. Paste this, or press "Use it offline" on the website.

<img src="images/icons/windows.svg" width="18" alt=""> **Windows** (PowerShell)

```powershell
curl.exe -L -o "$HOME\Downloads\bitmend.html" https://1five1.github.io/bitmend/; start "$HOME\Downloads\bitmend.html"
```

<img src="images/icons/mac.svg" width="18" alt=""> **Mac**

```sh
curl -L -o ~/Downloads/bitmend.html https://1five1.github.io/bitmend/ && open ~/Downloads/bitmend.html
```

<img src="images/icons/linux.svg" width="18" alt=""> **Linux**

```sh
curl -L -o ~/Downloads/bitmend.html https://1five1.github.io/bitmend/ && xdg-open ~/Downloads/bitmend.html
```

## Download the program (you type commands)

You don't need this if the website works for you. It does the same repairs, only faster on hard files.

<img src="images/icons/windows.svg" width="18" alt=""> **Windows** (PowerShell)

```powershell
curl.exe -L -o bitmend.exe https://github.com/1five1/bitmend/releases/latest/download/bitmend-windows.exe
.\bitmend photo.jpg
```

<img src="images/icons/mac.svg" width="18" alt=""> **Mac**

```sh
curl -L -o bitmend https://github.com/1five1/bitmend/releases/latest/download/bitmend-mac
chmod +x bitmend
./bitmend photo.jpg
```

<img src="images/icons/linux.svg" width="18" alt=""> **Linux** (on a Raspberry Pi, use `bitmend-linux-arm`)

```sh
curl -L -o bitmend https://github.com/1five1/bitmend/releases/latest/download/bitmend-linux
chmod +x bitmend
./bitmend photo.jpg
```

It takes files and whole folders. Add `check` to only look, or `--help` to see everything. To uninstall, delete the file.

**What you'll see:**

```text
patched     holiday/garden.jpg
  fixed     96.4% of the picture is back in place
  lost      3.6% of the picture: those bytes are blank in the file, so nothing can bring them back
  saved     holiday/garden_repaired.jpg
partly      holiday/plans.zip
  fixed     letter.txt, list.txt
  lost      plan.txt: every single bit was tried and none fits, so there is more than one error
  saved     holiday/plans_repaired.zip
not fixed   holiday/noise.jpg
  why       nothing in it looks like picture data any more
  try       another copy of it, if you have one: --with copy2.jpg
Checked 9 files in 1 folder. 6 fine, 2 repaired, 1 not fixed.
```

<details>
<summary>For scripts and AI agents</summary>

Add `--json` for one line per file. The [guide for agents](skills/bitmend/SKILL.md) explains the rest. Copy that folder into your agent's skills folder.

```json
{"file":"holiday/garden.jpg","kind":"jpeg","result":"rebuilt","note":"...","type":"patched","percent":96.4,"fixed":["96.4% of the picture is back in place"],"lost":[{"what":"3.6% of the picture","why":"those bytes are blank in the file, so nothing can bring them back"}],"why":"the colours below the lost piece are a best guess","saved":"holiday/garden_repaired.jpg"}
{"file":"holiday/fine.jpg","kind":"jpeg","result":"fine","note":"nothing wrong was found","type":"fine","percent":null,"fixed":[],"lost":[],"why":null,"saved":null}
```

It ends with 0 when everything is fine or repaired, 1 when something still needs you, and 2 for a mistake in the command.

</details>

<details>
<summary>Build it yourself instead</summary>

This makes the program from the code on your own computer. Paste one line at a
time.

#### <img src="images/icons/windows.svg" width="20" alt=""> Windows (PowerShell)

**1. Install Rust,** the free program that builds the tool.

```powershell
winget install -e --id Rustlang.Rustup
```

**2. Close PowerShell and open it again,** so it notices Rust. Then get the version
of Rust that works without Visual Studio.

```powershell
rustup toolchain install stable-gnu
```

**3. Download the code and build it.** This can take a few minutes.

```powershell
cargo +stable-gnu install --git https://github.com/1five1/bitmend
```

#### <img src="images/icons/mac.svg" width="20" alt=""> Mac

**1. Install Apple's building tools,** which Rust needs. Press Install in the box
that pops up, and wait for it to finish.

```sh
xcode-select --install
```

**2. Install Rust,** the free program that builds the tool.

```sh
curl -sSf https://sh.rustup.rs | sh -s -- -y
```

**3. Tell this window where Rust is.** New windows already know.

```sh
. ~/.cargo/env
```

**4. Download the code and build it.** This can take a few minutes.

```sh
cargo install --git https://github.com/1five1/bitmend
```

#### <img src="images/icons/linux.svg" width="20" alt=""> Linux (Ubuntu, Debian, Mint)

**1. Install the building tools** that Rust needs.

```sh
sudo apt install -y build-essential curl
```

**2. Install Rust,** the free program that builds the tool.

```sh
curl -sSf https://sh.rustup.rs | sh -s -- -y
```

**3. Tell this window where Rust is.** New windows already know.

```sh
. ~/.cargo/env
```

**4. Download the code and build it.** This can take a few minutes.

```sh
cargo install --git https://github.com/1five1/bitmend
```

After that, type `bitmend` in any folder, without the `./` or `.\` in front.

To rebuild the website, run `website/build.sh`. It also needs Node and Rust's
`wasm32-unknown-unknown` target.

</details>

## Privacy

Nothing is uploaded, and there are no cookies or tracking. The website remembers one thing, only in your own browser: that it already asked you for a star, so it never asks twice. GitHub hosts the website and
[logs visitors' IP addresses for security](https://docs.github.com/en/pages/getting-started-with-github-pages/what-is-github-pages). If you save the website, you don't visit GitHub at all.

## About

It was called bitflip-repair up to version 0.9.2.3.

**Idea, design and decisions by 1five1.** The code was written entirely by AI:
<img src="images/icons/credit-1.svg" width="18" alt=""> Anthropic's Claude and <img src="images/icons/credit-2.svg" width="18" alt=""> OpenAI's Astra.

It took about 11 billion tokens (92% Astra, 8% Claude), or about US$9,000 in
equivalent API token spend.

**Have a file that really broke?** [Please send it](CONTRIBUTING.md), if there's nothing private in it.

[MIT license](LICENSE).
