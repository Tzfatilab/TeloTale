# Installation

Installing has four parts:

1. Get Python 3.10 or newer.
2. Download this repository and install the GUI.
3. Install the external analysis tools (Dorado, samtools, minimap2; modkit only
   for methylation). The app does not need R.
4. Point the GUI at your Dorado models and reference genomes.

**Which computer?** Use the native instructions for macOS (Apple Silicon or Intel)
or Linux; qualify the target desktop and tools before release. On Windows, install inside **WSL2** (a Linux system built into
Windows 10 and 11), because samtools and minimap2 have no official Windows
versions; see [Windows](#windows) below.

The first download is large: the repository is about 250 MB, and the GUI
library (PySide6) is several hundred MB more. On a slow connection each step can
take several minutes with no visible progress. Let it finish.

samtools indexing uses syntax compatible with 1.13 and newer. Modkit is needed
for requested pileup; Dorado/model files are POD5 prerequisites. References and
models remain external unless approved for distribution. See the
[release checklist](packaging/README.md). WSLg does not certify standalone Linux
or macOS desktops; POD5/GPU compatibility requires actual model/executable/kit tests.

## 1. Python 3.10 or newer

Check which version you have:

```bash
python3 --version
```

Use Python 3.10 or newer with dependency wheels available for your platform.
A higher version number alone does not establish compatibility.

**On macOS the built-in `python3` is often 3.9, which is too old.** Use one of
these instead:

- **Miniforge or Conda** (common on bioinformatics machines): check
  `~/miniforge3/bin/python --version`. If it is 3.10 or newer, use
  `~/miniforge3/bin/python` in place of `python3` in step 2.
- **Homebrew:** `brew install python@3.13`, then use `python3.13`.
- **python.org:** download the macOS installer from https://www.python.org/downloads/.

## 2. Download and install the GUI

**Updating an existing checkout after the package reorganization:** rerun
`python -m pip install -e .` in the GUI environment. Regenerate old shortcuts
if they still launch `dorado_gui.main`; the installed `telomere-analyzer` command
is unchanged. Saved profiles and results do not need conversion.


**TeloTale is a private repository for now.** You need a GitHub account that
the lab has invited to `Tzfatilab/TeloTale`; accept the invitation in the email
from GitHub, or at https://github.com/Tzfatilab/TeloTale.

```bash
git clone https://github.com/Tzfatilab/TeloTale.git
cd TeloTale
```

When git asks for a **Username**, enter your GitHub user name. For the
**Password**, paste a GitHub personal access token, not your account password,
which GitHub no longer accepts here. Create one at github.com → Settings →
Developer settings → Personal access tokens, with read access to
`Tzfatilab/TeloTale` (write access only if you will push changes). To avoid
typing it again for later updates, first run
`git config --global credential.helper osxkeychain` on macOS, which keeps it in
the Keychain. On Linux and WSL2, `git config --global credential.helper store`
keeps it in a plain-text file in your home folder.

The commands below create a `.venv` folder inside the project, a private
virtual environment that holds the GUI's Python packages (PySide6, Plotly,
openpyxl, reportlab). It keeps them apart from any other Python or Conda setup
on the machine. Nothing is installed system-wide.

### macOS

Tested on an Apple Silicon Mac with Miniforge Python 3.13. Replace `python3`
with the Python from step 1 if your default one is older than 3.10.

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install --upgrade pip
./.venv/bin/python -m pip install -e .
./.venv/bin/telomere-analyzer
```

### Linux

Most distributions include Python 3.10 or newer (`python3 --version`). On
Ubuntu or Debian, first install Python tooling and the Qt system libraries:

```bash
sudo apt update
sudo apt install -y python3-venv python3-pip git libegl1 libgl1 \
    libxcb-cursor0 libxkbcommon-x11-0 libfontconfig1 libdbus-1-3
```

PySide6's Python wheels require these native libraries. `QT_QPA_PLATFORM=offscreen`
still requires them for Qt imports and headless GUI checks.

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install --upgrade pip
./.venv/bin/python -m pip install -e .
./.venv/bin/telomere-analyzer
```

### Windows

**Recommended: WSL2.** The analysis tools run on Linux, and WSL2 gives Windows
a full Ubuntu system whose windows (including this GUI) open on the normal
Windows desktop.

1. Open PowerShell **as administrator** and run `wsl --install -d Ubuntu`.
   Restart when asked, then open **Ubuntu** from the Start menu and choose a
   user name and password.
2. In the Ubuntu window, install Git, Python, the tools and the libraries the
   GUI needs:

   ```bash
   sudo apt update
   sudo apt install -y git python3-venv python3-pip samtools minimap2 \
       libxcb-cursor0 libegl1 libgl1 libxkbcommon-x11-0 libfontconfig1 libdbus-1-3
   ```

3. Follow the [Linux](#linux) steps above, inside the Ubuntu window, starting
   with `git clone`.

Notes for WSL2:

- Keep sequencing data and output folders inside Ubuntu (for example
  `~/NanoporeRuns`); folders on the Windows drive (`/mnt/c/...`) work but are
  much slower. In File Explorer, Ubuntu's files are under **Linux**.
- Use the Linux build of Dorado inside Ubuntu. GPU basecalling there needs an
  NVIDIA card with a current Windows driver that supports CUDA on WSL; without
  one, basecall elsewhere and start the GUI from FASTQ or BAM input.
- The Linux app icon script below also works in WSL2.

**Native Windows (advanced).** The GUI itself installs on Windows, but you must
supply Windows builds of samtools and minimap2 yourself (Bioconda does not make
them), and these setups are not tested:

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\telomere-analyzer.exe
```

If pip ends with `Successfully installed ... PySide6 ...`, the GUI is installed.
`python -m telotale.ui.main`, run with the `.venv` Python from the project
folder, also starts it.

### Opening the GUI again later

The launcher works from any folder. On macOS and Linux run:

```bash
~/TeloTale/.venv/bin/telomere-analyzer
```

Adjust the path if you cloned the repository elsewhere. A warning on startup
about a missing `Consolas` font is harmless.

### macOS: app icon for double-click launching

To start the GUI from an icon instead of Terminal, first install the analysis
tools (step 3). Then, from the project folder, in a Terminal where `dorado`,
`samtools` and `minimap2` work (also `modkit` for methylation), run:

```bash
bash packaging/macos/make_app.sh
```

This creates **TeloTale.app** in `~/Applications`, with a shortcut on
the Desktop. It uses the chromosome icon in `packaging/macos/`. Spotlight finds
it by name, and while it is running you can right-click its Dock icon and
choose **Options → Keep in Dock**.

Apps opened from Finder do not see the Terminal `PATH`, so the script saves your
current `PATH` into the app. Rerun the script if you install or move tools, or
move the project folder. GUI messages go to
`~/Library/Logs/telomere-analyzer.log`.

### Linux: app icon for double-click launching

After installation, from the project folder run this in a terminal where your
analysis tools work:

```bash
bash packaging/linux/make_app.sh
```

This adds **TeloTale** to the application menu and, when a desktop
folder is available, creates a desktop shortcut with the chromosome icon.
If prompted, right-click the shortcut and select **Allow Launching**.
Messages are saved to `~/.local/state/telomere-analyzer/telotale.ui.log` (or under
`XDG_STATE_HOME` when set). The launcher captures the terminal's `PATH`.
Rerun the script after moving the project or changing tool locations.

### Windows: app icon for double-click launching

After installation, from the project folder run in PowerShell:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\packaging\windows\make_app.ps1
```

This creates **TeloTale** shortcuts on the Desktop and in the Start
menu, using the chromosome icon. The GUI opens without a terminal window.
Run the script in an environment where your analysis tools work; it saves that
`PATH` for the shortcut. Rerun it after moving the project or changing tool
locations. The execution-policy option applies only to this command.

## 3. Analysis tools

The GUI calls these programs. They must be installed separately and available
in `PATH`:

| Tool | Needed for |
| --- | --- |
| R / Rscript | Optional: standalone legacy scripts and R/Python validation only |
| Dorado and a compatible model | Basecalling and demultiplexing POD5 input |
| samtools | BAM input and mapping |
| minimap2 | Mapping to a reference |
| modkit | Methylation pileup, when requested, and when refiltering a run that had methylation |

Check what is already available:

```bash
which dorado samtools minimap2 modkit
```

Each missing tool prints nothing, or prints a "not found" message.

The GUI workflow runs in Python, including multiple canonical motifs, figures,
filtering, mapping and methylation reports. R is optional for the standalone
legacy scripts or validation; otherwise skip the next section.

### Optional R packages for legacy scripts and validation

Skip this section for the GUI workflow. R is needed only when running the
legacy scripts directly or comparing Python results against R.

For Python/R comparison tests, see the [validation requirements](tests/README.md#automated-quality-gates).
The following broader installation also supports direct legacy-script execution.
Install optional packages before running those scripts; this command installs only
what is missing:

```bash
Rscript -e '
cran <- c("optparse","conflicted","dplyr","readr","purrr","stringr","ggplot2",
          "future","logr","testit","survival","jsonlite","plotly","htmltools",
          "shiny","htmlwidgets","RColorBrewer","tidyr","gridExtra","fuzzyjoin","readxl")
bioc <- c("BiocGenerics","S4Vectors","IRanges","Biostrings")
repos <- "https://cloud.r-project.org"
miss <- setdiff(cran, rownames(installed.packages()))
if (length(miss)) install.packages(miss, repos = repos)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = repos)
miss <- setdiff(bioc, rownames(installed.packages()))
if (length(miss)) BiocManager::install(miss, update = FALSE, ask = FALSE)
cat("Still missing:", setdiff(c(cran, bioc), rownames(installed.packages())), "\n")'
```

The last line should print `Still missing:` with nothing after it.

### Other tools

- **Dorado:** download the build for your platform from Oxford Nanopore's
  [Dorado page](https://github.com/nanoporetech/dorado), unpack it, and add its
  `bin` folder to `PATH`, for example on macOS
  `export PATH="/Applications/dorado-1.4.0-osx-arm64/bin:$PATH"` in `~/.zshrc`.
  Download the basecalling model separately.
- **samtools and minimap2:** `brew install samtools minimap2` on macOS,
  `sudo apt install samtools minimap2` on Ubuntu/Debian (and WSL2), or
  `conda install -c bioconda samtools minimap2` on macOS or Linux.
- **modkit:** `conda install -c bioconda ont-modkit`, or a release from
  https://github.com/nanoporetech/modkit.

## 4. First-time setup in the GUI

Dorado models and reference FASTA files are not included. In the GUI:

1. Open **Settings & Configuration → App settings**.
2. Set the Dorado model folder, the reference genomes and the default output
   folder, then click **Save app settings**.
3. On **Pipeline Setup**, choose the profile, input, output and analysis steps.

## Switching from the earlier Dorado_Automataion_API install

TeloTale is installed in its own folder, next to any earlier copy, which keeps
working. Saved profiles and app settings are kept per user, not in the project
folder, so the new version starts with them.

Both versions read the same saved profiles. When TeloTale saves a profile, it
stores the post-analysis settings (mapping and methylation thresholds) under a
new name, which the earlier version does not recognise: for that profile, the
earlier version then uses its default post-analysis settings. This only matters
if you keep using the earlier version and changed those settings from their
defaults; if so, export the profile from the earlier version first
(**Settings & Configuration → Export**) so you can import it there again.

Saved settings that point at files bundled with the earlier copy (reference
genomes, the Dorado model, `NanoTel.R`) switch to TeloTale's own copies
automatically, when TeloTale has the same file. Files you chose from other
folders are kept as they are.

To make the app icon open TeloTale instead, rerun the icon script from the
TeloTale folder (see the app icon sections above). The earlier copy can be
deleted once you no longer need it.

## Update

Close the GUI, then from the project folder run:

```bash
git pull --ff-only
./.venv/bin/python -m pip install -e .
```

On Windows, use `.\.venv\Scripts\python.exe` for the second command.
