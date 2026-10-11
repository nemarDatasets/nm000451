# sourcedata

Original release files of the source dataset, as far as they can be redistributed.

## Release files stored under their release names (added 2026-10-11)

5 release files of Mendeley Data record 'IED during and outside tDCS' (zip of 5 EDF) are listed under `sourcedata/IED during and outside tDCS/` with their release paths.
They take no extra storage: each is a git-annex pointer to the same content as the BIDS file named in
`sourcedata/SOURCEDATA_POINTERS.tsv`.

- 0 are `identical`: byte for byte the released file.
- 5 are `scrubbed`: the privacy-scrubbed copy used in the BIDS part, not the released bytes. The EDF headers had the patient field (a surname) and the start date (day of month set to 01) scrubbed; 11 duplicate channel labels got the suffix ` #2`; the data records are identical. The release file `IED*-bipol_Segment_1.edf` is stored as `IEDstar-bipol_Segment_1.edf` because `*` is not a valid file-name character on Windows.

The unscrubbed originals are not redistributed here; they remain available from the public source.
