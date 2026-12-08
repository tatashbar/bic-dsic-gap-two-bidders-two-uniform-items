# Verification package

For "Bayesian auctions earn strictly more than dominant-strategy auctions for two bidders and two uniform items: a certified gap", version 1.5.

## Layout and authorship

- `programs_A/` : the certificates, the programs that found them and their verifiers.
- `programs_B/` : a second set of programs, written independently of the first (no code shared; only the data format of the certificates was taken over), which re-verifies every certificate, constructs the explicit allocation rules and evaluates the dominant-strategy bound; with their saved outputs. In both sets, comment lines and default path strings that referred to the author's working files were edited so that the package runs from a fresh unzip; the code is otherwise unchanged. In version 1.1 the label of one output line of `programs_B/verify_cert.py` was corrected, in the program and in its three saved outputs, from "threshold form on [0,1)" to "threshold form, t in [0, max q_i]" (see below); the numbers it prints are unchanged.
- `programs_B/fang_stream_manifest.json` : data by Jiarui Fang (see NOTICE.md); unmodified.
- Version 1.5 adds the certificate of a fourth menu (`programs_A/cert_lower_env32.json`, with `programs_B/cells_env32.json` and `programs_B/expost_rule_env32.json`), the certificate of Theorem 4.2 (`programs_A/cert_upper_rt1_N64.json`), the two verifiers of Theorem 4.2 (`programs_A/verify_rt1.py`, `programs_B/verify_rt1_own.py`), the programs that found the two new certificates, and their saved outputs. The new certificate of the lower bound contains a rational whose numerator and denominator have 10,902 digits, longer than Python's default limit for converting integer strings; `programs_A/verify_lower.py`, `programs_B/verify_cert.py`, `programs_B/exact_expost.py` and `programs_B/flow_check.py` therefore gain one line, `sys.set_int_max_str_digits(0)`, which lifts that limit. It does not affect what they compute. The new programs were written for this version in the same way as before: the verifiers of Theorem 4.2 were written separately from each other and share only the data format.

## Software

- Python 3.11.0
- numpy 2.4.2
- scipy 1.17.1
- sympy 1.14.0

The verifiers of Theorems 3.2 and 4.1 use only the Python standard library. `stream_check.py` uses the standard library. `stream_recheck.py` needs NumPy and SymPy. The programs that produced the certificates (not needed for verification) need NumPy and SciPy.

All commands are run from the folder `verification/` (the folder containing this file). Times are those of one complete run of all commands on an ordinary desktop under load.

## Theorem 3.2: Bayesian lower bounds

    python programs_A/verify_lower.py programs_A/cert_lower_N16.json
    python programs_A/verify_lower.py programs_A/cert_lower_N32_s9992.json
    python programs_A/verify_lower.py programs_A/cert_lower_PL24b_s.json

Expected: a line starting `VERIFIED:` with revenue 0.8905601785840204, 0.892190753703993 and 0.8925062283008579 respectively. Time: about 20 seconds, 2 minutes and 1.5 minutes.

Second verifier (recomputes the cells itself and writes them to the file named last):

    python programs_B/verify_cert.py programs_A/cert_lower_N16.json programs_B/cells_N16.json
    python programs_B/verify_cert.py programs_A/cert_lower_N32_s9992.json programs_B/cells_N32.json
    python programs_B/verify_cert.py programs_A/cert_lower_PL24b_s.json programs_B/cells_PL24b.json

Expected: lines M1 to M5 all reporting `True` / `OK`, and the same revenues. Time: under a minute, about 12 minutes and about 8 minutes. Saved outputs: `programs_B/out_verify*.txt`.

The slack of the supply condition (1) as a function of t (the numbers quoted at the end of Section 3 of the paper):

    python programs_A/slack_profile.py programs_A/cert_lower_N16.json
    python programs_A/slack_profile.py programs_A/cert_lower_N32_s9992.json
    python programs_A/slack_profile.py programs_A/cert_lower_PL24b_s.json

Expected, for each item: the largest allocation probability qmax (31/32, 78687/80000 and 989530521/1000000000); the minimum of the slack over [0, qmax] (1.986360e-04, 6.206794e-06 and 5.892897e-06), equal to the least slack of the set form over the upper level sets; the slack (1 - t)^2 / 2 above qmax, for example 5.000e-07 at t = 999/1000; minimum 0 over [0, 1], attained at t = 1; and `slack >= 0 for every t: True`. Time: seconds. Saved output: `programs_A/out_slack_profile.txt`. The line "threshold form, t in [0, max q_i]: least gap" of the second verifier prints the same minimum; it is not the infimum over [0, 1), which is zero.

Explicit ex-post allocation rules (Lemma 3.1), by exact integer maximum flow, re-checked from scratch:

    python programs_B/exact_expost.py programs_A/cert_lower_N16.json programs_B/cells_N16.json programs_B/expost_rule.json
    python programs_B/exact_expost.py programs_A/cert_lower_N32_s9992.json programs_B/cells_N32.json programs_B/expost_rule_N32.json
    python programs_B/exact_expost.py programs_A/cert_lower_PL24b_s.json programs_B/cells_PL24b.json programs_B/expost_rule_PL24b.json

Expected: for each item a statement that the rule exists and passes the re-check. Time: seconds for the first menu, one to two minutes for the others. Saved outputs: `programs_B/out_expost*.txt`.

### The fourth menu (new in version 1.5): lower bound 0.893600608274

    python programs_A/verify_lower.py programs_A/cert_lower_env32.json
    python programs_B/verify_cert.py programs_A/cert_lower_env32.json programs_B/cells_env32.json
    python programs_B/exact_expost.py programs_A/cert_lower_env32.json programs_B/cells_env32.json programs_B/expost_rule_env32.json

Expected: `VERIFIED: pieces 1119 cells with positive area 1119 | revenue = 0.8936006082746258 (exact rational with denominator of 10902 digits)`; lines M1 to M5 all reporting `True` / `OK`, with "symmetric in the items: False" (the menu is not symmetric in the two items; the allocation rule is built for each item separately), least supply slack 1.537397e-07 for item 1 and 8.827938e-07 for item 2; and, for each item (377 and 391 value classes), that the maximum flow equals the demand and the recovered rule passes the re-check. Note: line M5 of `verify_cert.py`, and the differences on the line after it, are displays rounded to the nearest last digit, for every menu (also in the saved outputs of earlier versions); here it shows 0.893600608275 while the exact revenue is 0.89360060827462585..., so the lower bound is stated as 0.893600608274. The bounds in the paper are always truncations of the exact rational. The exact rational is the `revenue` field of the certificate. These runs take minutes to tens of minutes; their times were not recorded. Saved outputs: `programs_A/out_verify_lower_env32.txt`, `programs_B/out_verify_env32.txt`, `programs_B/out_expost_env32.txt`.

## Theorem 4.1: Bayesian upper bound 0.894537330

    python programs_A/verify_upper.py programs_A/cert_upper_N32.json
    python programs_B/verify_upper_own.py programs_A/cert_upper_N32.json

Expected: `VERIFIED: N = 32, K = 32; upper bound = 0.8945373299661254`, and `ALL CONDITIONS HOLD: True`. Time: seconds.

## Theorem 4.2 (new in version 1.5): Bayesian upper bound 0.893926593180

    python programs_A/verify_rt1.py programs_A/cert_upper_rt1_N64.json
    python programs_B/verify_rt1_own.py programs_A/cert_upper_rt1_N64.json

Expected: `VERIFIED (order-1 field): N = 64, K = 128; upper bound = 0.893926593180; largest divergence = 3 - 9.984e-08` with the exact bound `140602495705489729/157286400000000000`, and from the second verifier four lines reporting `True` and `CHECKED: upper bound = 0.893926593180` with the same exact value. The exact value is 0.89392659317963745...; 0.893926593180 is it rounded up. Only the standard library is used. Saved outputs: `programs_A/out_verify_rt1_N64.txt`, `programs_B/out_verify_rt1_own_N64.txt`.

## Theorem 5.1 and the bound 0.884476380 for dominant-strategy auctions

Run from inside `programs_B/` (the program reads `fang_stream_manifest.json` from the current folder and writes `stream_bound.json` there):

    cd programs_B
    python stream_check.py cert 60000
    cd ..

Expected last line: `FINAL certified upper bound for the dominant-strategy optimum: 0.884476379093`. Exact integer arithmetic with upward rounding. Time: 30 to 40 minutes. With `cert 3000` it gives 0.885669895 in about three minutes, which already suffices for the separation.

Separate re-evaluation by a second, separately written program (exact check of the hypotheses of Theorem 5.1 with SymPy first; then Bernstein enclosures in floating point with upward padding, exact integration on the boxes where the maximum is decided):

    python programs_A/stream_recheck.py 15000

Expected: last line but one: 'Part 2: I <= 0.442236021, hence OPT_DSIC <= 2 I <= 0.884472053'. Time: about 10 minutes. Saved output: `programs_A/out_stream_recheck.txt`.

## Other programs (not needed to verify the theorems)

- `programs_A/certify_lower.py`, `make_upper_cert.py`, `bic_dual_lp.py`, `menu_from_lp.py`, `primal_pl_lp.py`: produced the certificates (floating-point linear programmes, then rounding to rationals and exact certification).
- `programs_A/repro_levels.py`: the table of Section 7 of the paper (floating point; several minutes).
- `programs_A/bic_lp_discrete.py`: exact Bayesian optimum on small value grids, a test of the method (`python programs_A/bic_lp_discrete.py upper 2` gives 1.59375 = 51/32, against the dominant-strategy optimum 25/16: Yao's two-point gap).
- `programs_B/flow_check.py`, `bic_lp_small.py`: additional sanity checks of the second set.
- The fourth menu (version 1.5) was found as follows, from inside `programs_A/` (NumPy and SciPy; floating point; the certificate does not depend on these steps, and solver versions may change the floating-point results):

      python primal_window.py 32 128 4
      python noconvex_primal.py 128 32
      python envelope_mesh.py noconv_n32_K128_False.npz 128 0 noconv_n32_K128_False.npz 0.99
      python menu_from_mesh.py noconv_n32_K128_False_envmesh_r0_K128_p0.99.npz menu_env32.npz
      python certify_menu.py menu_env32.npz 1000000000 1 1 cert_lower_env32.json

  The first command gives a starting guess for the windows of the linear programme; the second maximises revenue on the uniform 32 x 32 grid, with and without the convexity inequalities (`noconv_n32_K128_False.npz` is the solution without them); the third builds the triangulation induced by the lower convex envelope of that solution (643 nodes, 1202 triangles) and maximises revenue over convex utilities on it, with allocation probabilities at most 0.99; the fourth extracts the menu; the fifth rounds it to rationals with denominator 10^9 and certifies it exactly (cells clipped against floating-point neighbour lists, accepted only because the exact areas sum to 1). Programs used: `primal_window.py`, `noconvex_primal.py`, `tri_primal.py`, `aligned_mesh.py`, `envelope_mesh.py`, `menu_from_mesh.py`, `certify_menu.py` (which uses `certify_lower.py`). Saved outputs: `out_noconvex_n32.txt`, `out_envelope_mesh_n32.txt`, `out_certify_env32.txt`. These runs take about half an hour to over an hour each.
- The certificate of Theorem 4.2 was found by `python make_rt1_cert.py 64 128 cert_upper_rt1_N64.json 1e-7` (from inside `programs_A/`; uses `dual_rt1.py`; about three hours): the linear programme that minimises the bound of Theorem 4.2, with the rows that define the conjugate generated as they become active and with the divergence condition tightened to 3 - 1e-7, then rounded to integers over D = 10^12 and repaired exactly. Saved output: `out_make_rt1_N64.txt`.
