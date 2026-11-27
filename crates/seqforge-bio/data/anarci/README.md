# ANARCI germline tables

`germlines.json` holds the IMGT-gapped germline V and J sequences (human, mouse and the
other species ANARCI carries) that variable-domain numbering aligns to. It is exported from
ANARCI by `tools/anarci_export.py`; the copy here has been exported (human, mouse, rat, rabbit, rhesus, pig, cow, alpaca). If it
were empty, the variable-domain schemes (`imgt`, `kabat`, `chothia`, `martin`, `aho`) say so. `eu` numbering of
constant regions does not need it.

`fixtures.json` (optional, from the same script) is ANARCI's own numbering of a few hundred
generated sequences in all five schemes; the test
`the_numbering_agrees_with_anarci_on_the_exported_fixtures` checks the engine against it.

Three of the 205 fixtures are ones ANARCI itself does not number completely; the test lists
them and skips them. See `tools/anarci_export.py` for how to produce both (WSL, Linux or
macOS).
