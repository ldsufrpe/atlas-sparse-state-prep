# Code redactions in the public release

Seven files of the published-method code (`code/competitors/`), present in four experiments, contained string constants with file paths on the machine where the original report was prepared. They cannot affect any result: every job ran on Linux, where these Windows paths do not exist, so a job that read one of them would have failed. They are used only by the report's own drivers, which the experiments do not call.

For the public release each such constant was set to `None`, and each `sys.path.insert` of such a path was replaced by a comment. Every changed line ends with or is the comment `# [public release] path on the report author's machine removed`. Nothing else changed.

As a consequence, these files no longer match the sha256 recorded in `experiment_log.json` (`inputs.code_sha256`) and in `results/code_freeze_sha256.txt`. The table gives both hashes. All other files under `code/` match the recorded hashes.

| File | Lines changed | sha256 recorded for the runs | sha256 in this repository | Experiments |
|---|---|---|---|---|
| `lilu_ngrande.py` | 8 | `8542dd2294a9680e49665a919e04e82750d7b13b45acd49dee62212a218b6e1b` | `455106f72751fd7114723d5b2e8defacb70b4d74c95a9b856bc4350dced3c206` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `lilu_sqsp.py` | 263 | `a68ada1b127306cca8b929f25bd974fd7ce5f8427e0b14973fb88f302f5c0a3a` | `c28a1382403fccd267f8c380a90a57afba4447fc55b706806dd0ef441b7d2749` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `lll_sqsp.py` | 326 | `732adfd211cd862499d1bc3f00bbd3af4359de6c5adccbe25eb66c42cf103d40` | `1842d77e8ea5a312fccb197bb8740ca9ef049685e7a27a654ad6f81babc6b860` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `report_run_qw.py` | 3, 5, 6 | `2136c7a4912e641304f732bc08c95c0aec386ae7aab30ff5bbf4bb70e12abcb6` | `55756e3ce522cfd487497f5a6563331795b0180d3b64f7644011feb2032fb513` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `run_afim_2026-10-31.py` | 3, 5 | `9d6f31ecc58edd9a2b4fc9583aab5fdfd8e7c11d2190a81977971d1cd041248c` | `6bc21fdbdfd7c809639dbeceb52d8b2144f82ebecb011acc3997af1daf6e06db` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `run_afim_v2.py` | 3, 5 | `15a80c4025e379f335955ddaf30fb98f776dba7d4c73d89b17a7ca088e66d10e` | `9b940cc9e3642bd14ee6b07cc8d89e01e61ac8e9fc291f16e65225d7b0761f9f` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
| `run_lll_big.py` | 6 | `d1092e8231a84ff883de588ca09c3d4d0cc659a748e3ef7cecd603f4eba952b9` | `a9dc8d7dd1cf0c6ed7d0759d1163f88c6d4f29854564fe08edab58ba04c52f66` | benchmark40, chen_instances, gf2_pretransform, random_replicates |
