
<!-- README.md is generated from README.Rmd. Please edit that file -->

# MultiMapR

<!-- badges: start -->

<!-- badges: end -->

**MultiMapR** is an R package for mapping and visualizing discrete
characters on phylogenies. It projects one or more morphological,
ecological, or molecular characters directly onto a tree — either at the
terminals or through ancestral state reconstruction — with support for
three topologies (phylogram, cladogram, fan) and export to
publication-ready PNG and PDF files.

## Installation

You can install the development version of MultiMapR from GitHub:

``` r
# install.packages("pak")
pak::pak("IsaacAE/MultiMapR")

# Or with remotes:
# install.packages("remotes")
remotes::install_github("IsaacAE/MultiMapR")
```

MultiMapR requires the `ape` package (\>= 5.0), which is installed
automatically as a dependency.

## Quick start

``` r
library(MultiMapR)

# Example data shipped with the package (NEXUS tree + CSV matrix)
tree  <- system.file("extdata", "bats_tre.tre", package = "MultiMapR")
chars <- system.file("extdata", "bats_matrix.csv", package = "MultiMapR")

# Pass file paths directly — the interactive menu opens automatically
execute_phylogeny(phylogeny = tree, character_data = chars)
```

Paths can be absolute or relative to your working directory (`getwd()`).
`execute_phylogeny()` also accepts in-memory objects if you have already
loaded the data:

``` r
data <- load_data(tree, chars)
execute_phylogeny(data$tree, data$characters)
```

Calling `execute_phylogeny()` opens an **interactive console menu** that
guides you through every option: mapping type, colours per state,
algorithm, tree topology, and export settings. Type `exit` at any prompt
to cancel.

## Graphical interface

If you prefer not to answer console prompts, launch the point-and-click
interface. It needs the suggested packages `shiny`, `bslib` (\>= 0.6.0)
and `htmltools`:

``` r
install.packages(c("shiny", "bslib"))

run_multimapr_app()                       # load files from the "Data" tab
run_multimapr_app(lang = "es")            # Spanish interface
run_multimapr_app(tree, chars)            # preload from files (paths as in the quick start)

d <- load_data(tree, chars)
run_multimapr_app(d$tree, d$characters)   # preload R objects
```

Figures are drawn with the same rendering engine as
`execute_phylogeny()`, so a figure configured in the interface and one
configured in the console menus are identical. Every option of the
console walkthrough is available, plus a few things the console cannot
offer: live preview, data-quality plots and an ACCTRAN / DELTRAN
comparison.

The app has two working tabs and a reference one.

### 1 · Data

<figure>
<img src="man/figures/README-gui-data.jpg"
alt="The Data tab with the bundled bat example loaded: summary cards, the per-character statistics table and the reading log." />
<figcaption aria-hidden="true">The Data tab with the bundled bat example
loaded: summary cards, the per-character statistics table and the
reading log.</figcaption>
</figure>

- **Input files** — a tree (Newick, NEXUS or TNT) and a character matrix
  (CSV, TNT `xread` or NEXUS), read with the same automatic format,
  separator, header and BOM detection as `load_data()`. “Reading options
  (advanced)” lets you force the format, the CSV separator, the species
  column and the header, replace spaces with `_` in species names, and
  drop tree tips that are absent from the matrix.
- **Example data** — the empty state offers a bundled bat data set
  (`inst/extdata/bats_tre.tre` + `bats_matrix.csv`, 17 tips × 209
  characters) so the interface can be tried without any file of your
  own.
- **Summary cards** — number of terminals (and whether the tree carries
  branch lengths), number of characters, and the percentage of missing
  (`?`) and inapplicable (`-`) cells.
- **Per-character statistics** — the `character_stats()` table, sortable
  by clicking a column header, with a sticky TOTAL row and a CSV
  download.
- **Overview** — the “Overview” tab of the matrix card draws the whole
  taxon × character matrix on one canvas (cells fit the width; taxon
  names appear when the cells are tall enough), with a strip above the
  columns coloured by parsimony class. Hovering gives taxon, character,
  state and class; clicking a column jumps to it in the “Matrix” tab;
  non-informative columns can be dimmed and the cell size changed.
- **Parsimony informativeness** — a column with the class of every
  character (informative, constant, autapomorphic) and the number of
  informative ones, and an “Only informative characters” filter when
  choosing what to map.
- **Completeness plots** — `plot_character_stats()` (stacked bars,
  sortable by name or by % missing / inapplicable) and
  `plot_character_completeness()` (taxon × character heat map, downloaded from the
  Matrix tab), each downloadable as PNG or PDF.
- **Reading messages** — a log of everything the readers reported:
  format and size of each file, names harmonised against the tree, tips
  missing from the matrix, tips dropped, polymorphisms found. Each line
  is tagged INFO / WARN / ERROR / OK, so colour is never the only
  indicator.
- When a file cannot be read, the tab shows which step failed, the
  message from R, and buttons to reopen the reading options or retry.

### 2 · Map characters

<figure>
<img src="man/figures/README-gui-map.jpg"
alt="The Map characters tab: three characters reconstructed with Fitch ACCTRAN, the state and colour cards on the left and the live preview." />
<figcaption aria-hidden="true">The Map characters tab: three characters
reconstructed with Fitch ACCTRAN, the state and colour cards on the left
and the live preview.</figcaption>
</figure>

The left panel holds six steps; only one is open at a time and each
header shows a summary of what it currently holds. Options that do not
apply are hidden, and options that exist but cannot be used (such as
branch lengths on a cladogram) are disabled with an explanation rather
than hidden.

| Step | Contents |
|----|----|
| **A · Mapping type** | Simple mapping (display as figures or as coloured terminal branches only, with figure shape and size; painting only the branches draws one character at a time) or ancestral reconstruction (branch superimposition or coloured tree + tip figures; depth-weighted majority or Fitch with ACCTRAN / DELTRAN / Unambiguous and the colour of ambiguous branches). |
| **B · Characters** | Searchable list with the number of states and % missing per character. Selection order is drawing order; ancestral reconstruction keeps the first 5 and says so. |
| **C · States and colours** | A global palette plus one card per character: every observed state can be recoloured or unticked (unticked states are drawn in grey). `?` (missing) and `-` (inapplicable) get their own colour per character in simple mapping and in the depth-weighted majority reconstruction (grey by default, and they appear in the legend); they take the ambiguity colour under Fitch. |
| **D · Tree** | Phylogram / cladogram / fan, branch lengths, ladderisation, branch width and terminal-branch stretch; for cladograms, the shape of the branch tips (round / flat / square) and the branch angle (30–60°, or stretched to the full width). |
| **E · Legend and view** | Legend on / off, its corner, size and whether the characters are stacked or side by side; species names on / off, with their size, distance to the tips and colour; preview height. |
| **F · Export** | PNG (300 dpi) or vector PDF, file name, automatic or custom dimensions in inches, “Download”, “Save to Exports/” and an “Export preview” at the chosen size. |

The preview regenerates whenever an option changes, with the same
proportions as the exported file (12 in wide, height growing with the
number of terminals; square for fan trees; for cladograms at a fixed
branch angle the width follows the height), so what you see is what you
export. It is always drawn on white in both themes. A mapping log
records the active characters, the number of branches left unresolved by
Fitch, and any warning (for example, that a cladogram ignores branch
lengths).

**Export preview.** The “Export preview” button (step F) opens a dialog
that renders the figure with the export engine at the width and height you
type, so text size, legend placement and proportions are exactly those of the
file. “Use these dimensions” copies them to the export settings.

**Comparing optimisations.** With Fitch, the “Compare ACCTRAN / DELTRAN”
button opens a two-column panel that draws both optimisations of the
current configuration side by side, each with its number of ambiguous
branches, and lets you adopt one of them without touching anything else.
It is the equivalent of the console option that keeps the configuration
and only changes the algorithm.

**Language and theme.** English and Spanish can be switched at any time
from the navigation bar without reloading or losing the configuration,
and there is a light and a dark theme. All the texts live in
`inst/app/i18n.txt` (`key|es|en`), so adding a language or fixing
wording does not require touching the R code.

“Save to Exports/” writes to the `Exports` folder of the working
directory, exactly as the console menu does, while “Download” sends the
file through the browser.

## Loading data

`load_data()` handles tree and character matrix reading in a single
call:

``` r
# Basic usage — auto-detects format, header, and BOM
d <- load_data("tree.tre", "characters.csv")

# Semicolon-separated CSV, species column identified by name
d <- load_data("tree.nex", "data.csv",
               sep = ";", species_col = "Taxon")

# Normalise spaces to underscores when tree uses "_" but CSV uses " "
d <- load_data("tree.tre", "data.csv", normalize_spaces = TRUE)

# Raise an error (instead of a warning) on tree/CSV mismatches
d <- load_data("tree.tre", "data.csv", strict = TRUE)
```

`load_data()` returns a list with two elements:

- `$tree` — a `phylo` object ready for ape and MultiMapR.
- `$characters` — a data frame with a `Species` column and one column
  per character.

### Supported input formats

**Phylogenetic tree**

| Extension | Format | Parser |
|----|----|----|
| `.tre`, `.tree`, `.nwk` | Newick | `ape::read.tree()` |
| `.nex`, `.nexus` | NEXUS | `ape::read.nexus()` |
| `.tnt`, `.ss` | TNT `tread` | converted to Newick, then `ape::read.tree()` |

Format is detected automatically from the file extension and content.
Mesquite-style numeric comments (`[0]`, `[1]`…) and Windows line endings
(`\r\n`) are cleaned before parsing.

**Character matrix**

The matrix can be a CSV, a TNT `xread` block or a NEXUS `MATRIX` block;
the format is detected from the extension and the first lines of the
file. For CSV files:

- First column: species names (header auto-detected).
- Remaining columns: discrete characters (text or numbers).
- Configurable separator (default `,`).
- Excel UTF-8 BOM removed automatically.
- Inapplicable (`-`) and unknown (`?`) states preserved and rendered in
  grey by default (their colour can be changed with `missing_colors`).
- Polymorphisms supported: `"0/1"`, `"urban,forest"`, `[01]` / `{01}` /
  `(0 1)` and `"01"` (ascending digits without separator; `"10"` or `"11"`
  are single multi-digit states). Every notation is stored as the same
  sorted text (`0/1`), so equal polymorphisms are the same state.
- A polymorphic taxon has no colour of its own: in the data matrix, the
  terminal symbols and the terminal branches it is divided into equal
  parts, one per state, each in that state's colour. Fitch uses the set of
  states, and nodes it leaves unresolved (Unambiguous mode) are drawn
  divided into their possible states.

Example CSV **with** header:

    Species,diet,locomotion,habitat
    Homo_sapiens,omnivore,bipedalism,terrestrial
    Pan_troglodytes,omnivore,quadrupedalism,arboreal
    Gorilla_gorilla,herbivore,quadrupedalism,terrestrial

Example CSV **without** header:

    Homo_sapiens,0,1,2
    Pan_troglodytes,0,0,1
    Gorilla_gorilla,1,0,0

## Mapping modes

### Simple mapping

Draws the tree in neutral grey and places **coloured symbols** (circle,
square, triangle, or diamond) at each terminal — one column per
character. Ideal for comparing state distributions without ancestral
inference.

- Supports **one or more characters simultaneously**.
- **Fan** topology: concentric rings of symbols around the tree.
- **Phylogram / cladogram**: symbol table to the right of tip labels.
- **Painting only the terminal branches** (no symbols) colours **one character at a time**: with several characters selected only the first is drawn (the interface and the console menu say so).

### Ancestral reconstruction — single character

Colours the **branches** of the tree according to the state inferred at
each internal node, using the algorithm chosen in the menu.

### Ancestral reconstruction — multi-character (up to 5)

Superimposes the reconstruction of several characters on the same tree
using **isotropic offsets** (equal in X and Y, computed at render time
from the actual canvas dimensions) so that each evolutionary history
remains readable without overlap.

## Ancestral reconstruction algorithms

### Default algorithm (depth-weighted majority)

Traverses internal nodes in post-order and assigns each edge the colour
that predominates among its descendants, prioritising the closest
internal nodes in the hierarchy. Fast, requires no extra parameters, and
works well for trees with many states.

**Missing and inapplicable data.** By default `?` and `-` tips are grey and,
like any other tip, take part in the majority vote. `missing_colors` gives them
their own colours, either for every character or per character; the chosen
colours are used on tip figures and branches and appear in the legend. It also
works in simple mapping, where it colours the tip figures (or terminal
branches); in the interface the same colours are picked on each character card:

``` r
# same colours for every character
execute_phylogeny(tree, data, missing_colors = c("?" = "grey85", "-" = "black"))

# one pair per character
execute_phylogeny(tree, data, missing_colors = list(
  char30 = c("?" = "grey85", "-" = "black"),
  char35 = c("?" = "#FFD1DC", "-" = "#5B2C6F")))
```

Under Fitch, `?` and `-` are always treated as fully ambiguous and drawn with
`ambiguity_color` (magenta by default), so `missing_colors` is ignored there.

### Fitch algorithm

Full implementation of the Fitch parsimony algorithm (Swofford &
Maddison, 1987) with three ambiguity-resolution modes:

| Mode | Behaviour |
|----|----|
| **ACCTRAN** | Accelerated transformation: resolves ambiguous nodes with the down-pass sets, so changes are placed as close to the root as possible and derived states propagate towards the tips. |
| **DELTRAN** | Delayed transformation: resolves ambiguous nodes with the MPR sets of the up-pass, inheriting the parent state whenever that is possible, so changes are delayed towards the tips and deep nodes stay plesiomorphic. |
| **Unambiguous** | A node is coloured only when its MPR set has exactly one member, i.e. when every most-parsimonious reconstruction of the tree agrees on its state. All other branches keep the ambiguity colour (magenta by default). |

The algorithm handles polytomies, polymorphic states, and missing data
out of the box. Down- and up-pass are computed with the Sankoff (1975)
dynamic program under an unordered (Fitch-equivalent) cost matrix; tree
length and per-node MPR sets were verified against Winclada/TNT on real
data.

## Parsimony-informative characters

A character is **parsimony-informative** when the number of steps it
needs depends on the tree, so it can favour some topologies over others.
In terms of its minimum (`m`) and maximum (`g`) number of steps over all
trees, it is informative when `m < g` (Farris, 1989).
`character_informativeness()` (and the `parsimony_class` / `informative`
columns of `character_stats()`) classify every character, treating
characters as unordered:

| Class | Meaning |
|----|----|
| `informative` | `m < g`. With simple states: at least two states, each present in at least two taxa. |
| `constant` | One state is compatible with every taxon: every tree needs 0 steps. |
| `autapomorphic` | It varies, but every tree needs the same number of steps (the other states each occur in one taxon). |
| `no_data` | Fewer than two taxa with data. |

Missing (`?`) and inapplicable (`-`) taxa are compatible with every
state, add no steps on any tree and are left out. A polymorphic taxon is
a set of possible states, as in the Fitch reconstruction, and no
counting rule is exact for it (ignoring polymorphic taxa misses
informative characters; counting them for each state declares
uninformative ones informative). The exact values are `g = n - max f(s)`,
with `n` the taxa with data and `f(s)` the number of taxa whose set of
states contains `s`, and `m = h - 1`, with `h` the smallest number of
states that appear in the set of every taxon.

``` r
character_informativeness(chars)   # character, n_scored, min_steps, max_steps, class
character_stats(chars)             # same classification next to the missing-data counts
```

In the interface the **Data** tab shows the class of every character
(and the number of informative ones), and step B of the mapping has an
“Only informative characters” filter. Non-informative characters can
still be mapped.

**Validation** (`tests/testthat/test-informativeness.R`). The
classification was checked against: the worked four-taxon example of the
Memorial University parsimony notes (steps on each of the three trees)
and the site patterns of the Wisconsin and Auckland lecture notes; every
four-taxon pattern, and random five-taxon ones, with polymorphisms and
missing data, against the Fitch length of phangorn on all possible trees
(informative if the length is not the same on every tree); the minimum
and maximum length of TreeSearch on the 30 published morphological
matrices it ships (4 826 characters, from Agnarsson 2004 to Zhu 2013, no
disagreement in class, minimum or maximum); and `ape::woodmouse` and
`phangorn::Laurasiatherian` against site-wise parsimony scores over
trees.

## Interactive menu (console walkthrough)

    === Welcome to MultiMapR ===

    Mapping type:
      1: Simple mapping — coloured symbols at terminals
      2: Ancestral reconstruction — branch colouring
    Select (1/2, or 'exit' to quit): _

    [ancestral reconstruction]

    Visualisation mode:
      1: Branch superimposition (one or more characters)
      2: Terminal symbols + coloured tree

    Reconstruction algorithm:
      1: Default (depth-weighted majority)
      2: Fitch (ACCTRAN / DELTRAN / Unambiguous)

    Fitch optimisation mode:
      1: ACCTRAN     (accelerated transformation — changes placed near the root)
      2: DELTRAN     (delayed transformation — changes delayed toward the tips)
      3: Unambiguous (only nodes with a single state in their MPR set)

    Branch width (positive number; Enter = 2):
      Reference: thin ≈ 1, normal ≈ 2, thick ≈ 4, very thick ≈ 8

    Tree type: phylogram / cladogram / fan

    Export the figure?
      1: Yes — save as file
      2: No — display in R window

    Output format:
      1: PNG (recommended for screen / presentations)
      2: PDF (vector, ideal for publications)

## Figure appearance

The same drawing options are available in `execute_phylogeny()`, in the
graphical interface (steps D and E) and in `export_multimapr_tree()`:

``` r
execute_phylogeny(tree, chars,
                  branch_width = 3,
                  tip_end      = "round",  # "round", "butt" (flat) or "square"
                  branch_angle = 45,       # cladogram branch angle; NULL = full width
                  show_labels  = TRUE,
                  label_size   = 1.2,      # multiplier of the automatic size
                  label_color  = "grey20",
                  show_legend  = TRUE,
                  legend_layout = "horizontal")
```

| Argument | Default | Effect |
|---|---|---|
| `tip_end` | `"round"` | Shape of the free branch ends (tips), any topology. At internal nodes the branches always meet in a closed joint. |
| `branch_angle` | `45` | Cladogram branch angle in degrees from the horizontal (10–80; 30–60 recommended). At 45° sibling branches meet at right angles. `NULL` stretches the tree to the full figure width. Ancestral reconstruction modes only; the simple mapping keeps the stretched layout. |
| `show_labels` | `TRUE` | Draw the species names. Hidden labels free their space for the tree and the terminal figures. |
| `label_size` | `1` | Multiplier of the automatic label size (which already depends on the number of terminals). |
| `label_color` | `"black"` | Colour of the species names (R colour name or hex code). |
| `label_offset` | `1` | Multiplier of the automatic gap between the tips and their names (`2` doubles it, `0` puts the names against the tips). In a fan it scales the gap before the labels. |
| `show_legend` | `TRUE` | Draw the legend of character states; when `FALSE` no space is reserved for it. |
| `legend_size` | `1` | Multiplier of the automatic legend size (symbols, state names and titles); the space reserved for the legend grows with it. |
| `legend_layout` | `"vertical"` | One legend block per character, stacked (`"vertical"`) or side by side (`"horizontal"`). Symbols, state names and titles are aligned across blocks, and the space the legend needs is reserved beside or below the tree. |

**Cladograms with several characters.** When two or three characters are
superimposed, each character is drawn as a lane parallel to the branch and the
lanes touch each other, so every branch reads as a single multicoloured
ribbon. Lanes are offset perpendicular to each branch: they keep the same order
and spacing on rising and falling branches, and at each node every lane of a
child branch starts from the same lane of its parent. Lanes are filled bands
that share their edges, so there are no gaps between them, and a parent band
stops at the join: where one child continues the branch in a straight line,
the continuation is drawn on top, so the corner of the side branch never
spills onto the sibling clade. Lanes converge best on
the nodes at the default 45°; smaller angles make the tree wider but move the
lane corners away from the nodes, which is why the interface limits the angle
to 30–60°.

The column headers of the terminal figures (coloured tree + tip figures) always
get room at the top of the figure, with or without a legend.


## Export

Exported files are saved to an `Exports/` folder in the current working
directory, created automatically if it does not exist.

Default dimensions scale with tip count:

    height  = n_tips × 0.25 + 2  (inches)
    width   = 12                  (inches)
            = max(6, 0.55 × height / tan(branch_angle) + 4)
                                  (cladograms at a fixed branch angle)
    resolution = 300 dpi          (PNG only)

Fan trees use equal width and height. When custom dimensions are
specified, the text size (`cex`) is rescaled proportionally so labels
never appear too small or overlap.

## Package architecture

    MultiMapR/
    │
    ├── R/
    │   ├── MultiMapR.R              ← Orchestrator: execute_phylogeny(),
    │   │                              .render_configured_mapping()
    │   ├── load_data.R              ← Data reading and validation
    │   ├── cli_menu.R               ← Interactive console menus and palettes
    │   ├── data_utils.R             ← Pure utilities (colours, alignment, cex)
    │   ├── core_render.R            ← Rendering engines and reconstruction
    │   ├── export_multimapr_tree.R  ← Universal export (PNG / PDF)
    │   ├── character_stats.R        ← Missing / inapplicable statistics and plots
    │   ├── default_alg.R            ← Default reconstruction algorithm
    │   ├── fitch.R                  ← Fitch algorithm (ACCTRAN/DELTRAN/Unambiguous),
    │   │                              provides external_algorithm()
    │   ├── gui.R                    ← run_multimapr_app(), theme, dictionary,
    │   │                              non-reactive helpers of the interface
    │   ├── gui_ui.R                 ← Interface layout and components
    │   └── gui_server.R             ← Interface server logic
    │
    ├── inst/
    │   ├── app/
    │   │   ├── i18n.txt             ← Interface dictionary (key|es|en)
    │   │   └── www/                 ← multimapr.css (design tokens),
    │   │                              multimapr.js, logo.svg
    │   └── extdata/                 ← Bat example data set used by the interface
    │
    └── DESCRIPTION                  ← Imports: ape (>= 5.0)
                                       Suggests: shiny, bslib, htmltools

Each module has a single responsibility. `core_render.R` never touches
disk; `load_data.R` never draws; `cli_menu.R` only handles console
input; the three `gui_*.R` files hold no rendering or reading logic of
their own — they build the same configuration list as
`setup_mapping_config()` and hand it to `.render_configured_mapping()`.
Everything else is internal and not exported.

### Interface internals

| File | Responsibility |
|----|----|
| `R/gui.R` | `run_multimapr_app()`, `bs_theme()`, dictionary reader, palette resolution, PNG rendering and export wrappers, ambiguous-branch counter. |
| `R/gui_ui.R` | Navbar, the three pages and the reusable components (character card, palette selector, legend-corner and topology pickers, log card, empty state). |
| `R/gui_server.R` | Reading and reconciling the data, statistics, character selection, colours, configuration, preview, log, export and the ACCTRAN / DELTRAN comparison. |
| `inst/app/www/multimapr.css` | Design tokens (colours, spacing, radii, shadows, type scale) for the light and dark themes, plus the component styles. |
| `inst/app/www/multimapr.js` | Colour-input binding, live language switch, theme switch, client-side character filtering and table sorting. |
| `inst/app/i18n.txt` | Every visible string, one `key|es|en` line each. Entries used with arguments are `sprintf()` formats. |

Static texts are emitted as `<span data-i18n="key">`, so the browser can
swap them when the language changes; server-rendered fragments are
translated in R with the current language. The palettes are the package
ones (so figures match the console output) and the statistics table is a
plain sortable table rather than `DT`, to avoid an extra dependency.

### Internal dispatch

`core_render.R` dispatches ancestral reconstruction via
`apply_ancestral_algorithm()`:

| `config$algorithm` | Function called | Config key used |
|----|----|----|
| `"majority"` | `default_algorithm(tree, tip_colors, edge_colors)` | — |
| `"fitch"` | `external_algorithm(tree, tip_colors, edge_colors, config)` | `config$fitch_mode` |

`config$fitch_mode` is a string (`"acctran"`, `"deltran"`, or
`"unambiguous"`) set by `cli_menu.R`.

## Function reference

| Function | Description |
|----|----|
| `execute_phylogeny(phylogeny, character_data, ...)` | Main orchestrator. Accepts file paths or in-memory objects. |
| `run_multimapr_app(tree, characters, lang, launch.browser, port, ...)` | Opens the graphical interface (Shiny). Both data arguments are optional; `lang` is `"en"` or `"es"`. |
| `load_data(tree_path, csv_path, ...)` | Loads and validates tree + character matrix. |
| `read_tree(tree_path, tree_format = "auto")` | Reads a tree file independently. |
| `read_characters(path, format = "auto", ...)` | Reads a matrix (CSV / TNT / NEXUS) independently. |
| `read_csv_characters(csv_path, ...)` | Reads a character CSV independently. |
| `validate_compatibility(tree, data)` | Checks tip-name/species-name agreement. |
| `character_stats(character_data, characters)` | Missing / inapplicable / scored counts per character. |
| `character_informativeness(character_data, characters)` | Minimum / maximum steps and class (informative, constant, autapomorphic) per character. |
| `plot_character_stats(character_data, ...)` | Stacked bar plot of data completeness per character. |
| `plot_character_completeness(character_data, ...)` | Taxon × character completeness heat map. |
| `export_multimapr_tree(tree, ...)` | Low-level export engine (PNG / PDF). |

## FAQ

**What R version is required?** R ≥ 4.1.0 and `ape` ≥ 5.0.

**My species names have spaces in the CSV but underscores in the tree.**
Use `load_data(..., normalize_spaces = TRUE)` to convert spaces to `_`
automatically before matching.

**How many characters can I map at once?** Simple mapping has no limit.
Ancestral reconstruction supports up to **5 characters** to keep the
superimposition readable.

**The figure looks fine on screen but tip labels are tiny in the PNG.**
Increase the height in inches via the custom dimensions menu. MultiMapR
rescales `cex` automatically to match your chosen canvas size.

**Fitch Unambiguous mode shows many branches in the ambiguity colour.**
That is the intended behaviour: only nodes whose MPR set has a single
member are coloured. Use ACCTRAN or DELTRAN if you need full branch
coverage, or the graphical interface to compare the two.

**Where are exported files saved?** “Save to Exports/” and the console
menu write to an `Exports/` folder inside your current working directory
(`getwd()`). The interface prints the full path under the export
buttons. “Download” instead saves wherever your browser puts downloads.

**The interface does not start.** It needs `shiny` and `bslib` (\>=
0.6.0): `install.packages(c("shiny", "bslib"))`. Fonts are loaded from
Google Fonts; without a connection the app falls back to system fonts
and everything else keeps working.

**Can I change the interface language or theme after opening it?** Yes.
Use the ES / EN buttons and the light / dark button in the navigation
bar; nothing is reloaded and the configuration is kept.
`run_multimapr_app(lang = "es")` only sets the initial language.

**Do the interface and the console produce the same figure?** Yes. Both
build the same configuration list and call the same rendering and export
engines; the preview even uses the proportions of the exported file.

## References

Fitch, W. M. (1971). Toward defining the course of evolution: minimum
change for a specific tree topology. *Systematic Zoology*, 20(4),
406–416.

Sankoff, D. (1975). Minimal mutation trees of sequences. *SIAM Journal
on Applied Mathematics*, 28(1), 35–42.

Farris, J. S. (1989). The retention index and the rescaled consistency
index. *Cladistics*, 5(4), 417–419.

Swofford, D. L. & Maddison, W. P. (1987). Reconstructing ancestral
character states under Wagner parsimony. *Mathematical Biosciences*,
87(2), 199–229.

Paradis, E. & Schliep, K. (2019). ape 5.0: an environment for modern
phylogenetics and evolutionary analyses in R. *Bioinformatics*, 35(3),
526–528.

Okabe, M. & Ito, K. (2008). Color Universal Design (CUD): how to make
figures and presentations that are friendly to colorblind people.

## Citation

    Alcántara Estrada, K. I., Linares Rios, J. & Díaz Cruz, J. A. MultiMapR:
    Mapping and Visualization of Discrete Characters on Phylogenies.
    R package. https://github.com/IsaacAE/MultiMapR

## License

GPL-3. See `LICENSE`.
