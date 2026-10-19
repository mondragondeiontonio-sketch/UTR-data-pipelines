# GitHub hosting record

- Repository: <https://github.com/mondragondeiontonio-sketch/UTR-data-pipelines>
- Visibility: private
- Default branch: `main`
- Initial commit: `bf65e777a00f727683df52b896d4a088075cee4d`
- R3 merge commit: `51f0faf8759c8ba81050121f33f1f189f58a01ca`
- Uploaded: 2026-10-19
- Scope: the 416 files listed in `PUBLIC_RELEASE_MANIFEST.json`, plus that manifest
  and this hosting record (418 tracked files). Current manifest payload: 478,537,691 bytes.
- Excluded by design: CoM content. The unrelated nested `UTR-data-download-QC/`
  directory is not part of the release manifest and is excluded via `.git/info/exclude`.
- R3 update: Sample varying-length subsets merged into `F141`; catalog has 81
  existing handles plus 6 supplementary Rabani views (87 versions). README,
  README_ZH, QC documentation and release manifests were refreshed in the same push.
- Documentation refresh (2026-10-20): `README_ZH.md` now carries the full
  14-family/87-version catalog, and task tables in both languages omit internal
  `F...` handles. Full task IDs, versions, hashes and fold counts remain in the
  catalog CSV/JSON.
- Unchanged: scientific admission status, official historical splits and dataset
  rights. This record does not promote scientific admission, replace official splits,
  or relicense third-party datasets. MIT covers original processing code only;
  dataset rights remain source-specific.
- Note: `RELEASE_STATUS.md`, `RELEASE_MANIFEST.json`, `SECURITY_SCAN.json` and
  `PUBLIC_RELEASE_MANIFEST.json` describe the current R3 candidate. The separate
  `release_data_final/` data package is not part of this Git repository.
