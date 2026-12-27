# Counterparty Risk and xVA

**[Exposure Paths and the Price of a Counterparty, in q/KDB+](https://rohanshiloh.github.io/xva-ccr/xVA.html)**

Part II of **Day, Life, Order, Path & Cash in q/KDB+**: I. Day, [*Market Risk VaR*](https://rohanshiloh.github.io/var-agg/) · II. Life, this paper · III. Order, [*Pre-Trade Risk*](https://rohanshiloh.github.io/Pre-Trade-Risk/) · IV. Path, [*Path Risk*](https://rohanshiloh.github.io/path-sequence-risk/) · V. Cash, [*Intraday Liquidity*](https://rohanshiloh.github.io/intraday-liquidity/). Built on [*Automatic Differentiation*](https://rohanshiloh.github.io/autodiff-q/). VaR is a quantile of one P&L over historical days. xVA is an expectation over every future date, on Monte Carlo paths. This repo builds it in pure q:

- Hull–White rates and GBM EURUSD, simulated exactly on a quarterly grid with a 10-day margin-of-risk twin
- swaps and FX forwards in three netting sets, two of them under CSAs (threshold, MTA, MPoR)
- EE, ENE, PFE 97.5%, EPE, effective EPE and EAD
- hazards stripped from CDS spreads; CVA, DVA and FVA; Hull–White wrong-way risk
- initial margin: SIMM-style IM from per-path sensitivities, CVA with IM, gap risk, MVA, and contingent collateral on a downgrade trigger
- the rating generator: the matrix log of a one-year transition table, repaired to the nearest valid one, run at any horizon to price the downgrade trigger on history's clock and on the CDS market's
- differential discounting: what each CSA's collateral terms are worth
- the margin period of risk stretched by CRE52's rules (trade count, illiquid collateral, disputes) and by internal add-ons for aged payments and concentration
- scarce resources per counterparty: SA-CCR EAD and RWA, leverage exposure, NSFR stable funding, and their annual cost
- all fourteen CVA sensitivities from one backward pass of the autodiff tape, then SA-CVA capital (MAR50)
- securities financing: a repo (GMRA) and a securities loan (GMSLA) with a hedge fund, margin sufficiency against the 99% move over a 5-day margin period, CRE22 exposure, and a joint collateral-and-stock stress
- settlement risk: each FX forward's receivable on delivery day, with and without payment-versus-payment
- pricing a new deal: incremental CVA, FVA and KVA as an all-in running spread, Euler allocation of CVA to trades from one backward pass, and a gate that checks a deal against the CS01 and PFE limits and never refuses a hedge
- desk oversight: CVA and exposure explains (market, trades, collateral), a CDS hedge, stress tests with trades and collateral shocked together, and limits
- CVA VaR: the xVA desk's own VaR, with CVA fully revalued under each day of the VaR paper's window on fixed paths, against delta and delta-gamma; its strip carries the window's label, `hist.1d.1-500`, and rolls up with the other desks
- operations: controls on the cube for shape, reference data, reconciliation, discounting drift and staleness, each with a planted fault

Read the paper: [rohanshiloh.github.io/xva-ccr/xVA.html](https://rohanshiloh.github.io/xva-ccr/xVA.html)

## Files

| File | What it is |
|---|---|
| `xVA.html` | The paper, with interactive figures, the source and the labs |
| `xva.q` | The library: simulation, book, credit, exposure, CVA on the tape, wrong-way risk, SA-CVA, oversight |
| `dump.q` | 107 tests, each PASS or FAIL |
| `mirror.py` | `xva.q` in NumPy, with the tape in Python; every number in the paper comes from it |
| `xva_check.py` | q against NumPy, QuantLib and the mirror, through PyKX |

## Run

`xva.q` loads two files from the companion repos. Copy them in, and refresh `var.q` whenever var-agg changes: the CVA VaR uses its window label; `.gitignore` keeps them out of commits.

```
cd ~/Code/xva-ccr && cp ../autodiff-q/ad.q ../var-agg/var.q .
cd ~/Code/xva-ccr && q dump.q
cd ~/Code/xva-ccr && python3 mirror.py
cd ~/Code/xva-ccr && python3 xva_check.py
```

- `q dump.q` needs kdb+ 4.0 or later, or KDB-X. It uses no modules, so it also runs on kdb+ 4.1.
- `mirror.py` needs only NumPy. It writes `res.json`, which `xva_check.py` reads.
- `q dump.q` and `xva_check.py` each take a few minutes: the CVA VaR revalues 500 days.
- `xva_check.py` needs `pip install pykx numpy QuantLib`, and a licensed PyKX so q runs embedded.

## Status

`q dump.q` passes all 107 tests on KDB-X 5.0, and `xva_check.py` passes against NumPy, QuantLib and the mirror. q agrees with `mirror.py` to 2e-7 or better, the paths and martingales digit for digit, and the Hull–White bonds with QuantLib to 4e-12.

## Related

- [Automatic Differentiation](https://rohanshiloh.github.io/autodiff-q/): the tape that `xva.q` is written in
- [Market Risk VaR](https://rohanshiloh.github.io/var-agg/): Part I; strips, the axis rule and `.var.roll`
