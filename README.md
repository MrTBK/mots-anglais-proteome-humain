# English words in the human proteome

This project searches for common English words inside human protein sequences using an Aho-Corasick finite-state automaton and a Tkinter desktop interface. Out of 2,964 filtered English words (3 letters or more), 679 appear across the 20,588 sequences of the UniProt human proteome (`UP000005640`), led by `ALL` in 6,519 sequences (31.66%) and 9,556 non-overlapping occurrences.

## Skills and technologies

| Area | Implementation in this repository |
| --- | --- |
| Python 3 standard library | File I/O, dictionaries, lists, string methods, and `os.path` with zero external runtime dependencies |
| String-matching algorithms | Aho-Corasick trie and BFS failure links implemented from scratch in `aho_corasick()` |
| Bioinformatics data parsing | Streaming FASTA sequence assembly (`read_sequences()`) keyed by UniProt accession ID |
| Complexity optimization | Reduction from `O(W * S)` nested loops to single-pass `O(M * |Sigma| + S + K)` matching |
| Desktop GUI development | Two-view `tkinter` interface with `Listbox`, `Text` tag highlighting, and `filedialog` |
| Technical documentation | LaTeX report (`rapport.tex`, `rapport.pdf`) and benchmark plots in `figures/` |

## Installation and usage

The scripts use Python 3 and the standard library only. On Linux distributions where Tkinter is packaged separately, install `python3-tk` before launching the GUI.

Run the CLI analysis:

```bash
python3 words_in_proteome.py
```

Launch the Tkinter desktop application:

```bash
python3 gui.py
```

When `english-common-words.txt` and `human-proteome.fasta` sit in the working directory, `gui.py` loads both files on startup.

## Dataset and results

| File | Raw size | Filtered content |
| --- | --- | --- |
| `english-common-words.txt` | 3,000 lines (25.2 KB) | 2,964 words (`len >= 3`), length 3 to 16, `M = 19,147` chars |
| `human-proteome.fasta` | 220,598 lines (13.7 MB) | 20,588 UniProt sequences, `S = 11,394,277` amino acids |

Parsing check on protein `O95139` returns 128 amino acids starting with `MTGYTPDEKLRLQQLRELRR`. Across the proteome, 679 English words appear between length 3 and 6, and no word of 7 letters or longer matches.

| Rank | Word | Matching sequences | Proteome share | Non-overlapping occurrences |
| --- | --- | ---: | ---: | ---: |
| 1 | `ALL` | 6,519 | 31.66% | 9,556 |
| 2 | `SEE` | 4,470 | 21.71% | 6,191 |
| 3 | `ILL` | 3,977 | 19.32% | 5,010 |
| 4 | `LEG` | 3,612 | 17.54% | 4,671 |
| 5 | `SEA` | 3,409 | 16.56% | 4,260 |

## Algorithm and complexity

Testing `word in seq` or `seq.count(word)` inside a double loop runs `W * N = 61,022,832` searches per pass, scanning roughly `3.38e10` amino acid positions per call (`83.434 s` total for both modes on Python 3.14).

The `aho_corasick(uw)` function compiles all 2,964 unique words into a 9,026-node trie with breadth-first failure links and propagated outputs. Each protein sequence is then scanned in one forward pass:

1. When `co=False`, `search_words_in_proteome()` tracks `ekhers[wid] != sid` so each word counts at most once per protein.
2. When `co=True`, `search_words_in_proteome()` checks `e-wl >= ekherp[wid]` to match Python `str.count()` non-overlapping behavior.

| Approach (both modes) | Time complexity | Amino acids scanned per pass | Measured runtime |
| --- | --- | ---: | ---: |
| Naive nested loops | `O(W * S)` | `3.38e10` | 83.434 s |
| Aho-Corasick automaton | `O(M * |Sigma| + S + K)` | `11,394,277` | 8.254 s (12.346 s in container) |

Memory usage measured with `tracemalloc` is 13.15 MiB (peak 13.29 MiB) for the loaded words and sequence dictionary, plus 3.19 MiB (peak 3.26 MiB) for the 9,026 automaton nodes.

![Aho-Corasick automaton example](figures/fig_aho_corasick.png)

![Execution time comparison](figures/fig_temps.png)

![Theoretical growth and character scans](figures/fig_complexite.png)

## Graphical interface

`gui.py` provides two views switched from the top bar:

1. View 1 (`Vue 1 : resume et analyse`) selects input files, runs the two-mode analysis, prints summary counters including `O95139`, and lists all 679 matched words sorted by sequence count. Double-clicking a row opens that word in View 2.
2. View 2 (`Vue 2 : rcherche mot et poteine`) searches any word across the loaded sequences, jumps directly to a protein by UniProt ID, and highlights non-overlapping matches inside the `Text` widget.

![GUI View 1](figures/fig_gui_vue1.png)

![GUI View 2](figures/fig_gui_vue2.png)

## Project files

| Path | Role |
| --- | --- |
| [words_in_proteome.py](words_in_proteome.py) | CLI entry point with `read_words`, `read_sequences`, `aho_corasick`, `search_words_in_proteome`, and `find_most_frequent_word` |
| [gui.py](gui.py) | Standalone Tkinter desktop interface |
| [english-common-words.txt](english-common-words.txt) | Input dictionary of 3,000 English words |
| [human-proteome.fasta](human-proteome.fasta) | UniProt human proteome sequences in FASTA format |
| [rapport.tex](rapport.tex) | LaTeX source for the French technical report |
| [rapport.pdf](rapport.pdf) | Compiled technical report |
| [figures/](figures/) | Report plots and GUI screenshots |

## Limitations

1. `gui.py` embeds its own copy of the file readers and Aho-Corasick functions so launching the GUI does not execute the top-level script in `words_in_proteome.py`.
2. Full proteome analysis in `gui.py` runs synchronously on the Tkinter event loop, which freezes the window for roughly 8 to 12 seconds during `lancer_analyse()`.
3. View 2 caps the matching protein `Listbox` at 300 entries to keep Tkinter rendering responsive.
4. `co=True` counts non-overlapping occurrences only, matching `str.count()` (`"AAAA".count("AAA") == 1`).
