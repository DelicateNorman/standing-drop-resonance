# Standing waves on a resonant liquid drop

Can a nonrotating capillary drop execute a nearly pure quadrupole motion with exact recurrence? The fourth degree oscillates at precisely three times the quadrupole frequency, so a small admixture may be essential.

[Research note](proof.pdf) · [Paper source](proof.tex) · [Leading profiles](profiles.png) · [Audit](audit.md) · [Development record](log.md)

Sections 1–8 give a necessary test on the leading profile and frequency. Sections 10–11 give exact projected branches and a high-order approximation in the full problem. The existence of an exact standing wave in the untruncated fluid remains unresolved.

## Exact tests

Run in this directory with Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0 as in the test run.

    sh run.sh
    cat output.txt

The first command verifies the coefficients, root intervals and independent projections. The second shows the reference output. No network connection is needed.

- [action.py](action.py) evaluates the averaged action in polar coordinates. It uses exact polynomials in the axial direction cosine, the cosine of twice the azimuth and the phase cosine. The associated angular basis in Section 3 uses ordinary Legendre polynomials. For the two resonant basis functions the script applies the explicit scale factors 1/3 and 2/15.
- [verify.py](verify.py) checks [coefficients.json](coefficients.json). Its five canonical rational strings list the coefficients of the reduced quartic in increasing order. Ratio intervals use integer endpoints divided by 1000. Intervals for the squared-frequency coefficient use endpoints divided by ten. The program verifies sign changes, branch separation and shifts at the endpoints, and rejects 17 altered inputs.
- [bernoulli.py](bernoulli.py) uses Cartesian direction cosines and both equations of the free boundary directly. Four exact rational evaluations of each of the two cubic projections are enough to test polynomial equality.
- [output.txt](output.txt) includes approximate root displays for convenience. Only exact rational and integer tests enter the certificate decision.

## Figure and paper

Regeneration was tested with NumPy 2.5.5, Matplotlib 3.11.2 and TeX Live with newtx and the other packages listed in the source. From a scratch copy run

    python3 -B figure.py
    pdflatex -halt-on-error proof.tex && pdflatex -halt-on-error proof.tex

[figure.py](figure.py) draws leading displacements on the undeformed sphere. The arithmetic checks do not certify existence of exact periodic solutions of the full system.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
