# Bump hunting in CMS dimuon data

A statistical analysis project: an unbinned likelihood ratio test for a localised excess (a "bump") in the dimuon invariant mass spectrum, with a simulated null distribution, two negative controls, a look elsewhere correction and a mass scale check.

**Business framing.** The same workflow answers "is this change in a metric real or noise, how big is it with an honest error bar, and how many places did I look before finding it?" It applies to A/B tests, anomaly detection and demand forecasting.

## Headline results

| Check | Result |
|---|---|
| J/$\psi$ mass from fit | $3.0927$ GeV (accepted $3.0969$ GeV, offset $-4.2$ MeV) |
| J/$\psi$ core width | $0.0246$ GeV (effective width $0.0377$ GeV) |
| J/$\psi$ yield | $7957 \pm 118$ (stat, extended profile likelihood) $\pm 167$ (signal shape) $\pm 34$ (background shape) |
| Goodness of fit | $\chi^2/\mathrm{ndf} = 1.01$, $p = 0.45$ |
| Crystal Ball against double Gaussian | $\Delta\mathrm{AIC} = -6.8$, $\chi^2/\mathrm{ndf} = 0.77$ (low mass tail preferred) |
| Mass scale | fractional offsets J/$\psi$ $-0.135 \pm 0.014\%$, $\psi(2S)$ $-0.21 \pm 0.14\%$, $\Upsilon(1S)$ $-0.19 \pm 0.05\%$ |
| Common fractional offset | $-0.140 \pm 0.014\%$, $\chi^2 = 1.5/2$ (constant offset: $\chi^2 = 9.9/2$, $p = 0.007$) |
| Wilks check, one fixed mass | fraction of toys at $q = 0$: $0.506$ from $5000$ toys; tail 10 to 20 percent below $\tfrac12\chi^2_1$ |
| Negative control (4 to 8 GeV), largest local significance | $Z_{\mathrm{local}} = 2.13$ at $5.52$ GeV |
| Negative control, global p-value | $p_{\mathrm{global}} = 0.47 \pm 0.04$ from $200$ toys |
| Gross and Vitells upper bound | $0.81$ (loose at this $p$; close to the toys in the tail) |
| Same sign control, largest local significance | $Z_{\mathrm{local}} = 2.41$ at $4.11$ GeV, approximate $p_{\mathrm{global}} = 0.28$ |
| Trials factor | $\approx 28 \pm 2$ |

The negative control shows no excess once the search across $167$ trial masses is accounted for. The same sign pairs, which cannot contain a neutral resonance, show nothing either. The fitted J/$\psi$ mass sits about $4$ MeV below the accepted value, and the $\psi(2S)$ and $\Upsilon(1S)$ sit low by the same fraction, about $0.14$ percent, which points to the uncalibrated muon momentum scale. A Crystal Ball signal with a low mass tail from final state radiation fits better than the double Gaussian. The yield is limited by modelling rather than statistics: the signal shape systematic ($167$ events) is larger than the statistical error ($118$), while the background is well constrained (shape systematic $34$ events), and a single Gaussian, which the data reject, would move the yield by about $350$ events.

![J/psi fit](Figures/jpsi_fit.png)
![Mass scale](Figures/mass_scale.png)
![Null distribution](Figures/toy_null_distribution.png)

## Method

**1. Invariant mass.** For two muons with four momenta $p_1$ and $p_2$,

$$M^2 = (E_1 + E_2)^2 - \left|\vec{p}_1 + \vec{p}_2\right|^2 ,$$

in units with $c = 1$. This is Lorentz invariant, so it is the right variable for finding a parent particle. I recompute it from the four vectors, check it against the supplied column, and check whether the few disagreements behave like rounding (growing with the boost $E/M$).

**2. Model.** In a mass window, with $x = (m - c)/h$ rescaled to $[-1, 1]$, the probability density for one event is a mixture

$$p(m) = (1 - f)\, B(m) + f\, S(m) ,$$

where the background and signal are

$$B(m) \propto \exp\!\left(a x + b x^2\right), \qquad S(m) = (1 - w)\,\mathcal{N}(m;\, \mu, \sigma^2) + w\,\mathcal{N}(m;\, \mu, k^2\sigma^2) \ \text{truncated to the window.}$$

The signal is a narrow core plus a wider component with a common mean, because the detector resolution differs from muon to muon. Both $B$ and $S$ are normalised over the window. The signal shape (single or double Gaussian) and the background order (with or without $b$) are chosen by the Akaike information criterion, $\mathrm{AIC} = 2k + 2\,\mathrm{NLL}$. As an alternative signal, the core Gaussian is replaced by a Crystal Ball (Gaussian core with a power law tail on the low mass side, for final state radiation); it contains the double Gaussian as a limit, so AIC compares them directly.

**3. Likelihood and test statistic.** For $N$ independent events the negative log likelihood is

$$\mathrm{NLL}(\theta) = -\sum_{i=1}^{N} \ln p(m_i;\, \theta) .$$

The test of signal against no signal uses

$$q = 2\left[\mathrm{NLL}(f = 0) - \mathrm{NLL}(\hat f)\right] \ge 0 , \qquad Z = \sqrt{q} .$$

**4. Where Wilks' theorem holds and where it fails.** Because $f \ge 0$, the null sits on a boundary, so at a fixed mass and width

$$q \sim \tfrac{1}{2}\chi^2_1 .$$

If $\mu$ and $\sigma$ also float, they are undefined when $f = 0$ (Davies' problem), and $q$ no longer follows a $\chi^2$ distribution. Toy Monte Carlo of the background only hypothesis shows both behaviours directly: $5000$ cheap toys at one fixed mass test $\tfrac12\chi^2_1$ into the tail, and $200$ toys with a full mass scan give the distribution of the maximum.

**5. Negative controls and look elsewhere effect.** In a region with no known resonance (4 to 8 GeV) I scan trial masses $m_0$, fixing $\mu = m_0$ and $\sigma = r\,m_0$ with $r$ the fractional resolution from the J/$\psi$ fit, and record

$$q_{\max} = \max_{m_0}\, q(m_0) .$$

The local and global p-values are

$$p_{\mathrm{local}} = \tfrac{1}{2}\,\mathrm{SF}_{\chi^2_1}(q_{\max}) , \qquad p_{\mathrm{global}} = \frac{\#\{\text{toys with } q_{\max}^{\mathrm{toy}} \ge q_{\max}^{\mathrm{obs}}\}}{N_{\mathrm{toys}}} ,$$

with binomial error $\sqrt{p(1-p)/N_{\mathrm{toys}}}$, and the trials factor is $p_{\mathrm{global}} / p_{\mathrm{local}}$. The Gross and Vitells upcrossing formula, $p_{\mathrm{global}}(u) \lesssim \tfrac12\mathrm{SF}_{\chi^2_1}(u) + \langle N_{u_0}\rangle e^{-(u-u_0)/2}$, gives an analytic cross check. Same sign muon pairs, which cannot come from a neutral resonance, are scanned the same way as a second negative control.

**6. Uncertainties.** The extended likelihood includes the Poisson fluctuation of the total count $N$. Because the shape part depends only on $f = \nu_s/\nu$, the extended profile in the signal yield $\nu_s$ follows from the conditional profile in $f$,

$$\mathrm{NLL}_{ext}(\nu_s) = \min_{\nu}\left[\nu - N\ln\nu + \mathrm{NLL}_{\mathrm{profile}}(\nu_s/\nu)\right],$$

and the 68 percent interval is where $2\,\Delta\mathrm{NLL}_{ext} = 1$. Holding $N$ fixed understates the yield error ($\pm 98$ against $\pm 118$). A Poisson bootstrap (resample size drawn from Poisson($N$), resample events with replacement, refit) checks that the two agree. Signal and background shape systematics come from the spread of the yield across the models that describe the data (AIC within 4 of the best and $\chi^2$ p-value above $0.05$). The background alternatives are an exponential of a cubic and a degree 3 Bernstein polynomial.

**7. Mass scale check.** A momentum scale error $\epsilon$ shifts every mass by the same fraction, $M \to (1+\epsilon)M$. I fit the $\psi(2S)$ and $\Upsilon(1S)$ with the same model, take the error on each peak position from a profile likelihood, and compare "offset proportional to mass" against "constant offset" with a $\chi^2$.

## Data

CMS 2010 dimuon open data, CERN Open Data Portal record 700 (file `MuRun2010B.csv`, 100,000 events), released under CC0. McCauley, T. (2014), Dimuon event information derived from the Run2010B public Mu dataset, DOI 10.7483/OPENDATA.CMS.CB8H.MFFA. The open data is for learning and does not support a full physics analysis (no systematics, simplified selection).

## Run it

```
pip install -r requirements.txt
# download the CSV from the CERN Open Data Portal and put it next to the notebook,
# or set the DATA_PATH environment variable; in Colab the notebook reads it from Google Drive
jupyter lab dimuon_bump_hunt.ipynb
```

The notebook also runs in Google Colab. Runtime is a few minutes with the defaults (200 scan toys, 5000 fixed mass toys, 200 bootstrap fits); set the environment variables `N_TOYS`, `N_TOYS_FIXED` and `N_BOOT` to change them. `make_synthetic_data.py` writes a simulated file with the same columns for testing the code only. Results from the synthetic file are never reported.

## Limitations

No detector systematics, background parameters held fixed in the scan (which makes $\tfrac12\chi^2_1$ slightly conservative), no muon momentum scale correction (the scale is measured to be about $0.14$ percent low but not corrected), shape systematics estimated from a handful of alternative models rather than a full study, statistical errors only in the mass scale check, and a finite number of toys, so p-values cannot go below $1/N_{\mathrm{toys}}$.

## Acknowledgements

I used Claude (Anthropic) as an assistant on this project. It helped debug the code and fix the explanations in the notebook. It also drafted several of the later additions, which I then ran on the real data and checked: the Crystal Ball signal shape, the mass scale check with the $\psi(2S)$ and $\Upsilon(1S)$, the extended profile likelihood and Poisson bootstrap, the Gross and Vitells cross check, the same sign control, the alternative background shapes and the appendix derivations. The analysis design, the runs on the real data and the interpretation of the results are my own.
