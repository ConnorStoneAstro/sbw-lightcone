---
title: "Surface-brightness-weighted host association for Rubin transients: calibration on simulations and agreement on real data"
---

+++ {"part": "abstract"}

Surface-brightness-weighted (SBW) host association assigns each galaxy near a transient a probability proportional to that galaxy’s model surface brightness at the transient position, and uses the fraction of the most probable galaxy’s light lying beyond the transient as a statistic for calling a transient hostless. We test the method, as implemented in the public `sbw_host` package, on four data sets with one fixed configuration: the DC2 and OpenUniverse2024 simulations processed with the Rubin pipelines, where the true host is known; the 1623 DES-SN5YR Type Ia supernovae, where a published host exists; and 690 supernova candidates in Rubin Data Preview 2, where there is no reference. Throughout, SBW is compared with the directional-light-radius (DLR) method computed on the same candidates. Among supernovae whose true host is a usable catalogue object, SBW gives the true host a mean probability of 97.6 per cent on DC2 and 98.6 per cent on OpenUniverse2024, and keeps it in the set of candidates with probability above 0.05 for 99.0 per cent of supernovae on both; DLR selects the true host for 92.4 and 97.0 per cent. The probabilities are calibrated on OpenUniverse2024 and too sharp on DC2, whose hosts are mostly bulges that an exponential light model under-extends. Counting every detectable supernova, including those whose host is missing from the object table, 2.3 per cent of the supernovae to which SBW assigns a host on DC2 have the wrong one, against 5.6 per cent for DLR; on OpenUniverse2024 the figures are 5.4 and 5.9 per cent, and nearly all of that contamination comes from faint hosts that the catalogue lacks or classifies as point sources. The two hostless statistics separate real transients from random positions equally well, and thresholds fixed in advance transfer between the simulations. On DES the published host is in the SBW credible set for 99.9 per cent of supernovae; on Data Preview 2 the DLR host is in it for 99.1 per cent of the transients to which DLR assigns a host. The dominant loss on every data set is the catalogue, not the association rule. An appendix compares SBW with the DELIGHT neural network on Rubin deep-drilling-field transients.

+++

:::{important} Status
Preliminary draft of 30 November 2026, circulated for comment. Numbers and figures are those of the analysis as it stands and may change. On this page every figure is the output of the analysis that it names, with the commands, inputs and choices that made it under *Provenance*, and the choices are listed with their alternatives in [Appendix G](#app:repro). The numbers in the text and in the tables are those of the draft and are not yet read from the result files.
:::

(sec:intro)=
# 1 Introduction

Most of what is learned from a transient depends on knowing which galaxy it came from. The host supplies the redshift when the transient has no spectrum, which is the case for nearly all of the supernovae that the Vera C. Rubin Observatory will find [@ivezic2019]; it supplies the stellar mass and star-formation rate used to standardise Type Ia supernovae and to study progenitors [@sullivan2006]; and photometric classifiers lean on host properties [@gagliano2021]. A wrong host gives a wrong redshift, and a wrong redshift puts a supernova at the wrong place on the Hubble diagram. @qu2024 propagated host mismatches through the full Dark Energy Survey (DES) five-year cosmology pipeline and found that a mismatch rate of 1.7 per cent after light-curve cuts shifts the dark-energy equation of state by $\Delta w = 0.0013 \pm 0.0026$. That is small because the rate is small. The purpose of a host-association method is to keep it small, and to say when it is not.

The standard method is the directional light radius (DLR). @sullivan2006 normalised the separation between a supernova and a galaxy by the size of the galaxy’s SExtractor [@bertin1996] ellipse in the direction of the supernova, because the nearest galaxy in arcseconds is sometimes the wrong one, and assigned the supernova to the galaxy with the smallest normalised separation. @gupta2016 named the quantity $d_{\rm DLR}$ and tested it on simulations, recovering the true host for 90 to 92 per cent of supernovae. The SDSS-II survey discarded candidates with $d_{\rm DLR}> 4$ [@sako2018], and DES adopted the same limit with ellipses measured on its coadded detection images [@qu2024; @des5yr]. DLR has three properties that matter here. It uses the second-moment ellipse of each galaxy and nothing else: brightness and concentration do not enter. It is a hard choice with no probability attached, so an ambiguous case and an unambiguous one are reported identically unless a separate confusion statistic is computed [@gupta2016; @qu2024]. Its threshold is a convention: @gupta2016 note that 4 was inherited from SDSS and that the value giving 98 per cent efficiency on their two simulated catalogues was 5.3 and 11.5, and @gagliano2021 raised it to 5 because Kron radii of deblended nearby galaxies are underestimated. @gagliano2021 also report that catalogue DLR fails for up to 30 per cent of low-redshift supernovae in Pan-STARRS, where large hosts are shredded into pieces, and @forster2022 trained a convolutional network, DELIGHT, to predict the host position directly from images for the same reason.

Surface-brightness-weighted (SBW) association starts from the assumption that every simulation of supernova positions already makes: a transient is found where its host’s light is. DC2 draws each supernova position from the Sérsic profile of the bulge or disc of its host [@dc2]; the SNANA host libraries used for OpenUniverse2024 and for the DES simulations place transients with probability proportional to the local surface brightness [@openuniverse2024; @qu2024; @kessler2009]; and @gupta2016 did the same. If that is how transients are distributed, then the probability that a given galaxy is the host of a transient at a given position is that galaxy’s surface brightness at the position divided by the summed surface brightness of all galaxies there. SBW evaluates this ratio from the parametric light models that survey catalogues provide. It returns a probability for every candidate, so ambiguity is reported and not hidden, and it has a natural statistic for the hostless case, the fraction of a galaxy’s light that lies farther out than the transient. Probabilistic association with an explicit treatment of an unseen host has been developed for fast radio bursts [@aggarwal2021]; SBW is a simpler construction aimed at survey catalogues with fitted light profiles, and it is implemented in the public `sbw_host` package [@sbwhost].

This paper measures how SBW behaves. It is not a contest between methods. DLR appears throughout because it is the reference the community knows, and because the relation between the two is itself a result. We ask four questions. Are the SBW probabilities honest, in the sense that candidates given probability $p$ are the true host a fraction $p$ of the time? What happens to every supernova an analyst would have in hand: is it given its true host, a wrong host, or none, and for which reason? How contaminated is the resulting sample of hosted supernovae? And do thresholds fixed on one simulation hold on another simulation and on real data? We answer them on two simulations with known hosts, DC2 as released in Rubin’s Data Preview 0.2 and OpenUniverse2024, and then check agreement with external references on real data: the published hosts of the DES five-year supernova sample, and Rubin Data Preview 2 (DP2), where no reference exists and SBW can only be compared with DLR and, in an appendix, with DELIGHT. One configuration is fixed in advance and used everywhere.

Section [2](#sec:method) defines the method, the conventions and the vocabulary. Section [3](#sec:data) describes the four data sets. Section [4](#sec:truth) gives the results against truth, Section [5](#sec:hostless) treats the hostless statistics and the transfer of thresholds, and Section [6](#sec:real) covers the real data. Section [7](#sec:discussion) discusses what the results mean for a Rubin analysis and where the test is limited. The appendices hold the DELIGHT comparison, two properties of the simulations that an association study must know about, catalogue conventions, supporting figures, and a description of how the analysis is recorded and reproduced.

(sec:method)=
# 2 Method and conventions

(sec:sbw)=
## 2.1 SBW probabilities

Let a transient lie at position $\mathbf{x}$ and let $i = 1 \dots N$ index the catalogue objects within a search radius of it that pass the candidate cuts of Section [2.4](#sec:candidates). Each candidate has a light model $I_i(\mathbf{x})$, its surface brightness in one band as a function of position. The SBW probability that candidate $i$ is the host is 

$$
P_{\rm SBW}(i) = \frac{I_i(\mathbf{x})}{\sum_{j=1}^{N} I_j(\mathbf{x})} .
$$ (eq:psbw)

This is Bayes’ theorem for a population of transients that traces light. If the rate of transients in a galaxy is proportional to its flux $F_i$ in the chosen band, and a transient in galaxy $i$ is located with probability density $I_i(\mathbf{x})/F_i$, the posterior probability of galaxy $i$ given the position is proportional to $F_i \times I_i(\mathbf{x})/F_i = I_i(\mathbf{x})$. No tunable parameter appears. The probabilities are relative: they sum to one over the candidates supplied, whether or not the true host is among them.

The light models used here are elliptical Sérsic profiles. For a candidate with total flux $F$, Sérsic index $n$, half-light semi-major axis $a$, axis ratio $q$ and position angle $\phi$, 

$$
I(m) = \frac{F\, b_n^{2n}}{2\pi\, n\, \Gamma(2n)\, q\, a^{2}} \exp\!\left(-b_n\, m^{1/n}\right),
$$ (eq:sersic)

where $m$ is the elliptical radius of the transient in units of $a$, 

$$
m^2 = \left(\frac{u}{a}\right)^2 + \left(\frac{v}{q a}\right)^2 ,
$$

with $u$ and $v$ the offsets of the transient from the galaxy centre along its major and minor axes, and $b_n$ is defined by $\Gamma(2n) = 2\gamma(2n, b_n)$ so that half the light falls inside $m = 1$. The baseline configuration uses an exponential profile, $n = 1$, for every candidate. Where the catalogue fit is itself a Gaussian mixture approximating a Sérsic profile, as in DP2, SBW evaluates that mixture (Section [2.4](#sec:candidates)).

(sec:flb)=
## 2.2 The hostless statistic

Because $P_{\rm SBW}$ is relative, a transient in empty sky still gives a probability near one to whichever galaxy has the least-negligible light there. Probability therefore cannot say whether a transient has a host. For that SBW uses the fraction of a candidate’s own light that lies outside the elliptical isophote through the transient, 

$$
f_{\rm lb}(m) = \frac{\Gamma\!\left(2n,\, b_n m^{1/n}\right)}{\Gamma(2n)} ,
$$ (eq:flb)

with $\Gamma(s, x)$ the upper incomplete gamma function. It is one at the centre of the galaxy, one half at the half-light isophote, and falls toward zero far outside. We write $f_{\rm lb}^{\rm best}$ for the value belonging to the most probable candidate. A transient is called *hostless* by SBW when $f_{\rm lb}^{\rm best} < 0.01$, or when no candidate has a usable light model. For an exponential profile $f_{\rm lb}= 0.01$ at $m = 3.96$, so this cut and the DLR limit of four ellipse radii describe ellipses of similar size when the two methods use the same ellipse. In this paper they do not (Section [2.3](#sec:dlr)).

(sec:dlr)=
## 2.3 DLR as implemented

For a candidate with ellipse semi-axes $A$ and $B$ and the transient at angle $\theta$ from the major axis and angular separation $s$, 

$$
d_{\rm DLR}= \frac{s}{{\rm DLR}}, \qquad {\rm DLR} = \frac{A B}{\sqrt{(B\cos\theta)^2 + (A\sin\theta)^2}} .
$$

The DLR host is the candidate with the smallest $d_{\rm DLR}$, provided $d_{\rm DLR}\le 4$; otherwise the transient is hostless under DLR. Following every published use of the method [@sullivan2006; @gupta2016; @gagliano2021; @qu2024], the ellipse is the second-moment ellipse of the object, with $A$ and $B$ the root-mean-square semi-axes, and not a fitted half-light ellipse. @gupta2016 found that fitted half-light radii degrade DLR because faint, poorly fitted neighbours receive radii that are too large. Using the moment ellipse also keeps DLR independent of the light model that SBW evaluates. If DLR were given SBW’s half-light ellipse the two would differ only by flux weighting, and their comparison would say little. DLR is applied to the same candidate list as SBW.

(sec:candidates)=
## 2.4 Candidates and light models

The same code runs on every data set. Only the adapter that turns catalogue columns into the light model of equation ([%s](#eq:sersic)) and the DLR ellipse changes. Candidates are the primary catalogue objects within $30^{\prime\prime}$ of the transient, which loses at most a fraction of a per cent of true hosts [@gupta2016]. Two cuts are then applied to the candidate list, in this order.

1.  *Point sources.* Objects with reference-band extendedness below 0.5 are removed. On DES DR2, which has no such column, objects with `EXTENDED_CLASS_COADD` below 2 are removed.

2.  *Usable measurement.* Objects without a finite, positive size and flux for the light model in the chosen band are removed.

No further quality cut is applied in the baseline. Both methods see the list that remains. The first cut removes 19 per cent of candidate pairs in DC2, 26 per cent in OpenUniverse2024, 17 per cent in DES and 34 per cent in DP2. The second removes 5, 9, 0.4 and 0 per cent. These cuts matter far more for the true hosts than their innocuous description suggests, and much of Section [4](#sec:truth) is about them.

The adapters are as follows; Appendix [C](#app:conventions) gives the column-level detail.

*DC2 and OpenUniverse2024* were processed with the Rubin Science Pipelines and carry CModel photometry, a fixed-index exponential plus de Vaucouleurs fit [@bosch2018]. The exponential light model takes the CModel exponential half-light radius and the total CModel flux in the $r$ band. Axis ratio and orientation come from the adaptive second moments of the object [@hirata2003] after subtraction of the point-spread-function moments, because the ellipticity column of the CModel fit is unusable in the DC2 processing (Appendix [C](#app:conventions)). The DLR ellipse is the same PSF-subtracted moment ellipse.

*DP2* carries two MultiProFit fits per object, an exponential and a free-index Sérsic, each with one shape for all bands and a flux per band. Both are fitted as Gaussian mixtures. SBW evaluates the fitted mixture of the exponential fit; the catalogue scale radius of that fit is not its half-light radius, which is larger by a factor 1.386, and the adapter applies this. The DLR ellipse is the PSF-subtracted moment ellipse in the $r$ band.

*DES DR2* [@desdr2] has SExtractor measurements only. The exponential light model is an $n = 1$ profile whose half-light size is the $r$-band `FLUX_RADIUS`, with the `FLUX_AUTO` flux and the axis ratio and orientation of the detection-image ellipse (`A_IMAGE`, `B_IMAGE`, `THETA_J2000`). The DLR ellipse is that same detection-image ellipse, which is the DES-SN definition [@qu2024]. These sizes are not corrected for the point-spread function.

(sec:vocab)=
## 2.5 Scoring and vocabulary

A reader planning an analysis wants to know, for a transient in hand, what the association does with it and how contaminated the sample of hosted transients is. We describe every result with the following terms.

*All* transients are those the data set provides. The *detectable* transients, which we call *the sample*, are those an analyst would have. In the simulations these are supernovae with a host in the truth catalogue, a true peak magnitude $r < 24$ and, for DC2, a peak inside the five simulated years, that lie within three half-light radii of their host (Section [3.1](#sec:dc2)). On real data every transient of the data set is in the sample. Supernovae whose true host has no catalogue object stay in the sample: an analyst has them too.

The pipeline calls each transient of the sample *rejected*, when the method makes a hostless call, or *hosted*. A hosted transient falls into one of three outcomes. Its true host is *recovered*. Or it has a *wrong host because the true host was not in the object table*: the host is absent from the catalogue, or was removed by one of the two candidate cuts, so no association rule could have found it. Or the *true host was available but not recovered*, which is a miss by the method. A rejected transient divides the same way by whether its true host was available. The *contamination* is the number of hosted transients with a wrong host, of either cause, divided by the number of hosted transients.

SBW *recovers* the true host when $P_{\rm SBW}({\rm true\ host}) \ge 0.05$. SBW returns probabilities, and its most probable candidate has no special standing, so no number in this paper scores whether the most probable candidate is the true host. We call the candidates with $P_{\rm SBW}\ge 0.05$ the *credible set*; Section [4.5](#sec:credible) shows that its mean size is 1.04 or less. DLR recovers the true host when its single choice is the true host. SBW and DLR *agree* when the DLR host is in the SBW credible set. We also quote the mean of $P_{\rm SBW}({\rm true\ host})$, which is the recovery rate that would result from drawing each host at random from the SBW probabilities and does not depend on a threshold.

Simulations give *recovery* of a true host. Real data give *agreement* with a reference that is not truth. We keep the two words apart.

Finally, the *usable-host* subset consists of the transients of the sample whose true or reference host survived both candidate cuts and has a DLR ellipse. Only there can an association be right, and every result that characterises the methods themselves, as opposed to the catalogue, is quoted on it. The placement accounting of Section [4.1](#sec:placement) is the one result that uses the whole sample.

(sec:fixed)=
## 2.6 Fixed operating points

The configuration was fixed before the results below were computed and is the same on every data set: exponential light model, $r$ band, $30^{\prime\prime}$ search radius, point-source cut at extendedness 0.5, SBW hostless when $f_{\rm lb}^{\rm best} < 0.01$, credible set at $P_{\rm SBW}\ge 0.05$, DLR on the moment ellipse with $d_{\rm DLR}\le 4$. Where a threshold is optimised on one data set, the optimum is shown only to test whether it transfers (Section [5](#sec:hostless)); it is never adopted. Proportions are quoted with 68 per cent Wilson intervals [@wilson1927] in square brackets. Table [%s](#tab:tiers) lists the data sets.

:::{table} The four data sets. *Candidates*: the catalogue searched for hosts. *Light model*: the catalogue quantities behind the exponential profile that SBW evaluates. *Reference*: what an association is scored against. $N_{\rm all}$: transients the data set provides. $N_{\rm detectable}$: simulated supernovae with a truth host, true peak $r < 24$ and, for DC2, a peak inside the simulated survey. $N_{\rm sample}$: detectable supernovae within three half-light radii of the host (simulations), or every transient (real data); this is the denominator of Fig. [%s](#fig:placement). $N_{\rm in\ table}$: sample transients whose true or reference host is a catalogue object within the search radius. $N_{\rm usable}$: those whose host also passed the point-source and usable-measurement cuts and has a DLR ellipse; this is the denominator of every other result. DP2 has no reference, so the last two columns are empty.
:label: tab:tiers

| Data set         | Candidates                 | Light model              | Reference      | $N_{\rm all}$ | $N_{\rm detectable}$ | $N_{\rm sample}$ | $N_{\rm in\ table}$ | $N_{\rm usable}$ |
|:-----------------|:---------------------------|:-------------------------|:---------------|--------------:|---------------------:|-----------------:|--------------------:|-----------------:|
| DC2 (DP0.2)      | DP0.2 Object table         | CModel disc radius       | truth host     |       394,022 |               39,352 |           31,955 |              30,806 |           30,642 |
| OpenUniverse2024 | Object table (`w_2024_22`) | CModel disc radius       | truth host     |       511,108 |               21,383 |           19,058 |              17,033 |           15,851 |
| DES-SN5YR        | DES DR2                    | SExtractor `FLUX_RADIUS` | published host |         1,623 |                      |            1,623 |               1,609 |            1,594 |
| Rubin DP2        | DP2 Object table           | MultiProFit exponential  | none           |           690 |                      |              690 |                     |                  |
:::

(sec:data)=
# 3 Data

(sec:dc2)=
## 3.1 DC2 as released in Data Preview 0.2

DC2 is the LSST Dark Energy Science Collaboration’s simulation of five years of the Rubin wide-fast-deep survey over 300 square degrees [@dc2], built on the cosmoDC2 galaxy catalogue [@korytov2019]. Rubin reprocessed its images with the Science Pipelines and released the result as Data Preview 0.2 (DP0.2; [@dp02docs]). We use the DP0.2 Object table for candidates, the DESC truth summary for the supernovae and their hosts, and the truth-match table released with DP0.2 to connect a truth host to its catalogue object.

Three properties of the simulation shape the sample. First, hosts were chosen with probability proportional to stellar mass and each supernova was assigned to the bulge or the disc of its host in proportion to the stellar mass of the component, with its position drawn from that component’s Sérsic profile, $n = 4$ or $n = 1$ [@dc2]. The hosts are therefore massive and bulge-dominated: 77 per cent of the supernovae in the usable-host subset have a host with bulge-to-total ratio above one half. Second, the profiles were not truncated. An $n = 4$ profile has 21 per cent of its light beyond three half-light radii and 4 per cent beyond ten, where an exponential has 4 per cent beyond three, so a large number of DC2 supernovae sit far outside the visible extent of their host, often on top of an unrelated galaxy. Third, the supernovae were placed on the mirror image of each host as it was rendered (Appendix [B](#app:sims)). This last property does not affect association, which uses the rendered image, but it does affect any statistic that relates supernova offsets to host shapes.

Of the 394,022 simulated supernovae, 354,053 have a host galaxy in the truth catalogue; DC2 made the others hostless on purpose. We keep those with a true peak magnitude $r < 24$ whose peak falls inside the five simulated years, 39,352 supernovae, so that the sample resembles what a survey would detect; the 89 per cent removed are the survey selection function. We then remove the 7,397 supernovae that lie more than three half-light radii from their host, measured on the truth ellipse of the dominant component. This is the only cut on the sample with a physical motivation: real galaxies do not have $n = 4$ light extending undiminished to ten half-light radii with supernovae in it, and Appendix [B](#app:sims) shows that the failure rate of every method is flat inside about one and a half half-light radii and climbs steeply toward three. The sample is the remaining 31,955 supernovae. For 1,149 of them the truth-match table links no DP0.2 object to the host. They remain in the sample with no reference object.

(sec:ou24)=
## 3.2 OpenUniverse2024

OpenUniverse2024 is a joint simulation of the Rubin and Roman surveys [@openuniverse2024]. Its Rubin images were processed with a later version of the Science Pipelines (weekly `w_2024_22`) through the same steps as DC2, and the resulting Object table has the same columns as DP0.2, so the DC2 analysis runs on it unchanged. It differs from DC2 in ways that make it a useful second test. Its transients were placed by SNANA [@kessler2009] with probability proportional to the local surface brightness of a bulge-plus-disc host model, the galaxies on that sky are different, and it has no mirror error (Appendix [B](#app:sims)). It also has two known defects that matter here [@openuniverse2024]. The correlation between transients and host properties was modelled incorrectly, so that hosts have stellar masses about one dex too low, and the Rubin exposures were simulated at 15 seconds where 30 was intended. The hosts are therefore faint and the coadds shallow: the median true host magnitude in the usable-host subset is $r = 22.9$, against 21.2 in DC2, and 85 per cent of those hosts are disc-dominated.

No truth-match table exists for this simulation. We built one with the rule that DC2 used [@dc2]: the nearest object within $1^{\prime\prime}$ of the truth position whose magnitude is within one magnitude of the truth value. Of 511,108 transients, 21,383 have a true peak $r < 24$, and 19,058 of those lie within three half-light radii of their host and form the sample. For 2,025 of them the host has no matched object.

(sec:des)=
## 3.3 DES-SN5YR

The real-data test with a reference uses the 1,623 Type Ia supernovae of the DES five-year sample [@des5yr; @sanchez2024] in its recalibrated release, each with a published host position. We use the release that follows the Dovekie recalibration of the photometry [@popovic2026dovekie; @popovic2026des]. The published host is itself a DLR assignment, made by DES on deep coadds of the supernova fields with $d_{\rm DLR}\le 4$ inside $15^{\prime\prime}$ [@qu2024]. It is a reference and not truth, and because it was produced by DLR, the DLR column of our comparison is expected to be close to 100 per cent. What the test can show is whether SBW, run on a shallower public catalogue with SExtractor light models, reaches the same hosts.

Candidates come from the DES DR2 coadd catalogue [@desdr2]. The published host position is matched to the nearest DR2 object within $1^{\prime\prime}$. A match exists for 1,609 supernovae. For 15 of these the matched object is classified as a point source and is removed by the first candidate cut, which leaves 1,594 supernovae with a usable published host.

(sec:dp2)=
## 3.4 Rubin Data Preview 2

The real-data test without a reference uses 690 supernova candidates from Rubin’s Data Preview 2 processing that have an acceptable SALT3 [@kenworthy2021] light-curve fit **\[TODO: credit the working-group sample and cite the DP2 release\]**. Candidates are DP2 Object-table entries within $30^{\prime\prime}$, a median of 64 per transient. No host is known for these transients, so SBW is compared with DLR and its internal consistency is checked across bands and light models.

A second DP2 sample, transients in the four deep-drilling fields selected with the ParSNIP classifier [@boone2021], is used only for the comparison with DELIGHT in Appendix [A](#app:delight), because it is the only sample for which DELIGHT predictions exist. Most of it turns out not to be supernovae.

(sec:random)=
## 3.5 Random positions

A hostless statistic has to be tested on positions that have no host. On every data set we draw ten random positions for each transient, uniformly in area in the annulus between $45^{\prime\prime}$ and $90^{\prime\prime}$ from it. The positions share the transient’s field, depth and local galaxy density, and the $30^{\prime\prime}$ search cone around a position never contains the transient’s own location. They pass through the same candidate cuts and the same association code. The correct answer at a random position is “hostless”.

(sec:truth)=
# 4 Calibration against truth

(sec:placement)=
## 4.1 Where every supernova goes

(fig:placement)=
:::{astra} outputs.dp02_miss_accounting_fig
:caption: What the association does with every detectable supernova. *Top:* DC2, 31,955 supernovae. *Bottom:* OpenUniverse2024, 19,058. Each pie is the whole sample, with SBW on the outer ring and DLR on the inner. Both rings start at twelve o’clock and run clockwise: hosted with the true host recovered (green; for SBW the true host has $P_{\rm SBW}\ge 0.05$, for DLR it is the host chosen); rejected as hostless with the true host not in the object table (grey); rejected although the true host was available (light blue); hosted with a wrong host because the true host was not in the object table (dark red), wrong by construction; and hosted with a wrong host although the true host was available (red), which is the method’s own failure. The rings are aligned on the boundary between the recovered supernovae and that failure (black line), so the two methods are compared by reading away from it on either side. The key gives each outcome as a percentage of the sample, the percentage assigned a host, and the contamination: the percentage of hosted supernovae whose host is wrong for either reason. The supernovae too faint to detect are not shown. Counts are in Table [%s](#tab:placement). *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_miss_accounting_fig
:caption: Continuation of [Figure %s](#fig:placement): OpenUniverse2024.
:::

:::{table} Placement of the detectable supernovae (Fig. [%s](#fig:placement)). Rows from “the sample” downward are counts of supernovae, with percentages of the sample in brackets unless marked “of hosted”, which are percentages of the supernovae to which that method assigned a host. *True host not in the object table*: the host has no matched catalogue object, or was removed by the point-source or usable-measurement cut; this row does not depend on the method. *Recovered*: for SBW, $P_{\rm SBW}({\rm true\ host}) \ge 0.05$; for DLR, the chosen host is the true host. *Real miss*: hosted, the true host was available to the method, and it was not recovered. *Contamination*: hosted supernovae with a wrong host of either cause, as a percentage of hosted supernovae, with its 68 per cent Wilson interval. *Rejected*: the method called the supernova hostless (SBW: $f_{\rm lb}^{\rm best} < 0.01$; DLR: no candidate with $d_{\rm DLR}\le 4$).
:label: tab:placement

|                                        |        DC2: SBW |        DC2: DLR | OpenUniverse2024: SBW | OpenUniverse2024: DLR |
|:---------------------------------------|----------------:|----------------:|----------------------:|----------------------:|
| all transients                         |         394,022 |                 |               511,108 |                       |
| detectable (true peak $r < 24$)        |          39,352 |                 |                21,383 |                       |
| the sample (within 3 half-light radii) |          31,955 |                 |                19,058 |                       |
| true host not in the object table      |   1,313 (4.11%) |                 |        3,207 (16.83%) |                       |
| hosted                                 | 30,422 (95.20%) | 29,994 (93.86%) |       16,110 (84.53%) |       16,341 (85.74%) |
| true host recovered                    |        (93.04%) |        (88.57%) |              (79.96%) |              (80.71%) |
| real miss                              |             293 |           1,314 |                    23 |                   123 |
| of hosted                              |           0.96% |           4.38% |                 0.14% |                 0.75% |
| wrong host, true host not in table     |             399 |             378 |                   849 |                   836 |
| of hosted                              |           1.31% |           1.26% |                 5.27% |                 5.12% |
| contamination, of hosted               |           2.27% |           5.64% |                 5.41% |                 5.87% |
|                                        |  \[2.19, 2.36\] |  \[5.51, 5.78\] |        \[5.24, 5.59\] |        \[5.69, 6.06\] |
| rejected                               |           1,533 |           1,961 |                 2,948 |                 2,717 |
| true host available                    |     619 (1.94%) |   1,026 (3.21%) |           590 (3.10%) |           346 (1.82%) |
| true host not in table                 |             914 |             935 |                 2,358 |                 2,371 |
:::

Figure [%s](#fig:placement) and Table [%s](#tab:placement) follow each supernova of the sample to its outcome. This is the only result quoted on the whole sample, so that the losses caused by the catalogue and the losses caused by the method appear side by side.

On DC2, SBW assigns a host to 95.2 per cent of the sample and recovers the true host for 93.0 per cent; DLR assigns a host to 93.9 per cent and recovers 88.6 per cent. The methods differ most in their real misses. SBW excludes an available true host for 293 hosted supernovae, 0.96 per cent of those it hosts. DLR chooses another object over an available true host for 1,314, or 4.38 per cent. DLR also rejects more supernovae whose host was available, 3.2 per cent of the sample against 1.9. The contamination of the hosted sample is 2.27 per cent for SBW and 5.64 per cent for DLR.

On OpenUniverse2024 the real misses are rarer still, 23 for SBW and 123 for DLR, and they are dwarfed by the catalogue. The true host is not in the object table for 16.8 per cent of the sample: 2,025 hosts have no matched object and 1,182 were removed by the candidate cuts, about 1,050 of them by the point-source cut. Both methods end with about 5 per cent of their hosted supernovae on a wrong object for this reason alone, and the contaminations are close, 5.41 and 5.87 per cent. Here SBW rejects more supernovae with an available host than DLR does, 3.1 per cent against 1.8, the reverse of DC2; Section [4.3](#sec:matrix) returns to this.

Two points follow. The first is that when the true host is not in the table, the two methods behave alike. SBW gives a wrong host to 399 of the 1,313 such supernovae in DC2 and DLR to 378; on OpenUniverse2024 the counts are 849 and 836 of 3,207. About 70 per cent of these supernovae are correctly left without a host by either method. With the true host gone, the outcome depends on whether some other galaxy happens to lie close enough, not on the rule applied. The second is that the hostless cut is what keeps the contamination from being far larger: without it every one of those supernovae would be assigned its nearest neighbour.

These numbers depend on the truth match only through the count of unmatched hosts. A nearest-object match within $1^{\prime\prime}$ finds a counterpart for 292 more DC2 hosts than the released truth-match table, 857 unmatched instead of 1,149. The two matchers name different objects for only 27 supernovae, and on the 30,779 for which they agree every method number is the same.

Removing the point-source cut returns some hosts and costs little (Appendix [E](#app:extnone)). On OpenUniverse2024 the number of true hosts missing from the table falls from 3,207 to 2,238, the fraction of the sample for which SBW recovers the true host rises from 80.0 to 83.5 per cent, and the SBW contamination stays at 5.4 per cent. On DC2, where hosts are bright, almost nothing changes.

(sec:reliability)=
## 4.2 Reliability of the probabilities

(fig:reliability)=
:::{astra} outputs.dp02_calibration
:caption: Reliability of $P_{\rm SBW}$ at the level of individual candidates. *Top:* DC2, 30,023 supernovae. *Bottom:* OpenUniverse2024, 15,261. The supernovae are those that SBW keeps as hosted and whose true host is usable; every candidate of theirs with $P_{\rm SBW}> 0.001$ is binned by its probability. *Upper panels:* the fraction of candidates in each bin that are the true host against the mean $P_{\rm SBW}$ of the bin, on logarithmic axes over the full range (left) and on linear axes above 0.5 (right); a calibrated probability lies on the dashed line. Error bars are 68 per cent Wilson intervals. *Lower panels:* the number of candidates (grey) and of true hosts (blue) per bin. The calibration error quoted in the left panels is the probability mass per supernova that falls in the wrong bin, $\sum_{\rm bins} |N_{\rm true} - \sum P_{\rm SBW}| / N_{\rm SN}$. *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_calibration
:caption: Continuation of [Figure %s](#fig:reliability): OpenUniverse2024.
:::

A probability is useful only if it is honest. Figure [%s](#fig:reliability) tests this for every candidate that SBW gives a non-negligible probability, not only for the most probable one: candidates are binned by $P_{\rm SBW}$, and in each bin the fraction that are the true host is compared with the mean probability of the bin.

On OpenUniverse2024 the points lie on the one-to-one line in every bin, from $P_{\rm SBW}= 10^{-3}$ to one, within their errors, and the calibration error is 0.003 per supernova. This is the expected result when the light model matches the way the transients were placed: OpenUniverse2024 placed them by surface brightness on hosts that are mostly discs, and SBW evaluates an exponential.

On DC2 the probabilities are too sharp. Candidates given a probability near 0.6 are the true host half the time, and those near 0.94 about 82 per cent of the time, while candidates given 0.01 are the true host about 9 per cent of the time and those given 0.002 about 3 per cent. The calibration error is 0.023 per supernova. The cause is the light model. Three quarters of DC2 hosts are bulges with $n = 4$ profiles from which the supernova positions were drawn without truncation, and an exponential model falls off much faster than such a profile, so a true host at a few half-light radii is given too little probability and its neighbour too much. Evaluating SBW with an $n = 4$ profile on the CModel bulge radius brings the DC2 points onto the line and the calibration error down to 0.008 (Section [4.6](#sec:models) and Fig. [%s](#fig:calprofile)). The miscalibration concerns few supernovae: on either simulation 96 per cent of supernovae are hosted with the true host at $P_{\rm SBW}> 0.5$, and most of those sit in the last bin, at probabilities indistinguishable from one, where the calibration is exact.

On DES, with the published host in place of truth, the same construction gives a calibration error of 0.012 on 1,589 supernovae.

(sec:matrix)=
## 4.3 SBW and DLR on the same supernovae

(fig:matrix)=
:::{astra} outputs.dp02_agreement_matrix
:caption: SBW against DLR on the usable-host subset. *Top:* DC2, 30,642 supernovae. *Bottom:* OpenUniverse2024, 15,851. *Left panels:* rows are the SBW outcome, namely $P_{\rm SBW}$ of the true host above 0.5, between 0.05 and 0.5, below 0.05 (the true host is excluded from the credible set), or a hostless call; columns are the DLR outcome, namely the true host chosen, another object chosen, or a hostless call. Each cell gives the number of supernovae and the percentage of the subset. *Right panels:* the same hostless rules applied to the random positions, where a hostless call is the correct answer for both methods. Shading follows the percentage. *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_agreement_matrix
:caption: Continuation of [Figure %s](#fig:matrix): OpenUniverse2024.
:::

Figure [%s](#fig:matrix) cross-tabulates the two methods on the supernovae for which either could have been right. On DC2 the true host is in the SBW credible set for 99.01 per cent \[98.95, 99.06\] of these supernovae and DLR chooses the true host for 92.36 per cent \[92.21, 92.51\]. On OpenUniverse2024 the figures are 99.05 per cent \[98.97, 99.12\] and 97.04 per cent \[96.90, 97.17\]. The mean probability SBW gives the true host is 97.63 per cent on DC2 and 98.64 per cent on OpenUniverse2024. These SBW figures use the probability alone. Requiring in addition that SBW does not call the supernova hostless gives 97.02 per cent on DC2 and 96.13 per cent on OpenUniverse2024, which is the SBW number to set beside the DLR one, since a DLR hostless call counts against DLR.

The off-diagonal cells show how the methods relate. On DC2, DLR chooses a wrong object for 1,314 supernovae. For 676 of them SBW gives the true host a probability above 0.5, and for 970 SBW assigns a host and the true host is in its credible set. DLR calls a further 1,026 supernovae hostless; for 462 of them SBW has the true host above 0.5. In the other direction, SBW excludes the true host for 293 supernovae, and DLR is also wrong for 286 of those and right for 2. The failures of SBW are close to a subset of the failures of DLR. The supernovae on which both fail share a cause: they lie far out in the wing of a DC2 bulge, on a neighbouring galaxy, and the cutouts of Appendix [F](#app:galleries) show SBW assigning that neighbour a probability near one.

On OpenUniverse2024 both methods are right far more often and the relation is less one-sided. DLR is wrong for 123 supernovae, of which SBW assigns a host with the true host in its credible set for 89. But SBW calls 590 supernovae hostless, and for 312 of those DLR chose the true host. They are concentrated on faint hosts (Section [4.4](#sec:hostmag)), where presumably the exponential half-light ellipse from CModel is small compared with the moment ellipse, so that the supernova lies outside the isophote enclosing 99 per cent of the model light while still inside four moment radii; we have not verified this object by object. They are the reason that SBW rejects more available hosts than DLR on this simulation.

The DLR host is in the SBW credible set for 95.48 per cent of the usable-host supernovae on DC2 and 96.74 per cent on OpenUniverse2024. Where it is not, or where DLR names no host, the true host is in the SBW credible set for 4.45 per cent of the subset on DC2 and is the DLR choice for 0.03 per cent; on OpenUniverse2024 the two figures are 2.41 and 0.83 per cent.

Recovery by either method falls with the angular separation between the supernova and its host, DLR sooner than SBW, and on DC2 DLR also loses a fifth or more of the hosts brighter than $r \approx 19$, which are large nearby galaxies whose supernovae lie at large angular offsets among many other objects (Fig. [%s](#fig:recoveryvs)). Agreement between the methods collapses at $d_{\rm DLR}= 4$ by construction (Fig. [%s](#fig:ddlr)).

(sec:hostmag)=
## 4.4 Recovery at fixed host magnitude

(fig:hostmag)=
:::{astra} outputs.ou24_dp02_comparison
:caption: Recovery at fixed host magnitude on the two simulations, on the usable-host subsets; DC2 is drawn solid and OpenUniverse2024 dashed. *(a)* The mean $P_{\rm SBW}$ of the true host (blue) and the fraction of supernovae for which DLR chooses the true host (orange), in bins of the true host’s $r$ magnitude, with 68 per cent bands. The grey curves are the fraction of sample hosts in each bin that are usable, which is the selection function of the catalogue. *(b)* The distributions of true host magnitude. Restricting OpenUniverse2024 to redshift below one, the range DC2 covers, removes 85 of its 15,851 supernovae and changes neither panel visibly.
:::

The two simulations have very different host populations, so their population-averaged numbers cannot be compared directly. Figure [%s](#fig:hostmag) compares them at fixed host magnitude, where association is the same problem of geometry and photometry in both. Between $r = 20$ and $r = 24$ the SBW curves of the two simulations agree and are close to one. Reweighting OpenUniverse2024 to the host-magnitude distribution of DC2 gives a mean $P_{\rm SBW}$ of the true host of 99.0 per cent and a DLR recovery of 94.8 per cent, against 97.6 and 92.4 per cent on DC2 itself; the remaining difference is the DC2 wing population, which OpenUniverse2024 does not have.

The grey curves are the more important feature of the figure. They show the fraction of sample hosts that are usable catalogue objects, and on OpenUniverse2024 that fraction is 94 per cent for hosts with $23 < r < 24$, 80 per cent for $24 < r < 25$, 57 per cent for $25 < r < 26$ and 16 per cent for $26 < r < 27$. Among the usable hosts fainter than $r = 25$ SBW also does worse than DLR, a mean probability of 92 per cent against a DLR recovery of 99 per cent at $25 < r < 26$; these are the faint-host hostless calls of Section [4.3](#sec:matrix). The low population-averaged recovery of OpenUniverse2024 over the whole sample, 82 per cent for SBW and 81 per cent for DLR, is this curve multiplied by a host population that is too faint. For sample supernovae with hosts brighter than $r = 24$ the true host is in the SBW credible set for 95.4 per cent, with no restriction to usable hosts.

(sec:credible)=
## 4.5 Credible sets

The credible set is the set of candidates with $P_{\rm SBW}$ above a threshold. Lowering the threshold raises the fraction of supernovae whose true host is in the set and enlarges the set. On the usable-host subset of DC2, a threshold of 0.05 covers the true host for 99.01 per cent of supernovae with a mean set size of 1.040, and a threshold of 0.01 covers 99.40 per cent with a mean size of 1.076. On OpenUniverse2024 the corresponding figures are 99.05 per cent with 1.015 candidates and 99.15 per cent with 1.030 (Fig. [%s](#fig:credible)). The curve of coverage against set size has its knee at a threshold of 0.020 on DC2 and 0.011 on OpenUniverse2024, and is flat enough between 0.01 and 0.05 that the DC2 knee applied to OpenUniverse2024 changes its coverage by 0.06 percentage points. The fixed value of 0.05 lies at the upper end of this range.

An alternative is to keep the $k$ most probable candidates. One candidate covers the true host for 97.92 per cent of DC2 supernovae and 98.79 per cent on OpenUniverse2024; two cover 99.74 and 99.28 per cent. The thresholded set recovers more than half of the gain of a second candidate at a mean cost of four hundredths of an extra candidate, because it is larger than one only when the association is ambiguous. That is the practical use of the probabilities: for about one supernova in twenty-five on DC2, and one in seventy on OpenUniverse2024, SBW reports that there are two plausible hosts, and it is right to.

(sec:models)=
## 4.6 Light models and bands

Table [%s](#tab:profiles) repeats the association with two other light models built from the same catalogues: an $n = 4$ profile on the CModel bulge radius, and a Gaussian on the PSF-subtracted moment ellipse. No model is best on both simulations. The $n = 4$ model keeps the true host in the credible set most often on both, 99.5 and 99.8 per cent, because its wide wings rarely exclude anything, and it is the best-calibrated model on bulge-dominated DC2 and the worst on disc-dominated OpenUniverse2024. The exponential is the best-calibrated on OpenUniverse2024 and three times worse than the $n = 4$ model on DC2. The Gaussian, which uses no fitted radius, is competitive on OpenUniverse2024, where CModel fits to faint hosts are poor, and the least reliable on DC2. The spread in mean probability among the three is about one percentage point on either simulation. We take the exponential as the baseline because it is the model that the DP2 Object table provides and the one whose behaviour on real data matters most.

:::{table} The three light models on the usable-host subsets, $r$ band (OU2024 is OpenUniverse2024). *Model*: exponential ($n = 1$ on the CModel disc radius), de Vaucouleurs ($n = 4$ on the CModel bulge radius), or Gaussian (on the PSF-subtracted moment ellipse). $\langle P \rangle$: mean $P_{\rm SBW}$ of the true host, in per cent. *In set*: percentage of supernovae whose true host has $P_{\rm SBW}\ge 0.05$. *Cal.*: calibration error per supernova as defined in Fig. [%s](#fig:reliability). The Gaussian rows are computed on the slightly different subsets for which that model is usable (30,688 and 15,853 supernovae). The DLR recovery does not depend on the SBW light model and is 92.4 per cent on DC2 and 97.0 per cent on OpenUniverse2024.
:label: tab:profiles

| Simulation | Model          | $\langle P \rangle$ | In set |  Cal. |
|:-----------|:---------------|--------------------:|-------:|------:|
| DC2        | exponential    |               97.63 |  99.01 | 0.023 |
|            | de Vaucouleurs |               97.22 |  99.53 | 0.008 |
|            | Gaussian       |               96.90 |  97.96 | 0.029 |
| OU2024     | exponential    |               98.64 |  99.05 | 0.003 |
|            | de Vaucouleurs |               98.26 |  99.80 | 0.013 |
|            | Gaussian       |               99.36 |  99.62 | 0.004 |
:::

Repeating the association in each of the six bands, on the supernovae whose true host has a usable light model in all of them, changes little: the mean probability of the true host and the DLR recovery vary by a few percentage points from $u$ to $y$, lowest in $u$, and the most probable SBW host differs from the $r$-band one for at most about two per cent of supernovae (Fig. [%s](#fig:bands)). The requirement of a usable model in every band is the catch. A host that is undetected in a band has no model there and drops out of the candidate list, so a blue band will lose faint hosts that the $r$ band keeps.

Stricter quality cuts on the candidates were tried on DC2 in an earlier configuration of this analysis and did not help. Requiring a clean CModel flag and a signal-to-noise ratio above five left the results unchanged, and adding a cut on blendedness removed about a tenth of the true hosts while barely reducing the failures, because the true hosts are as blended as their neighbours. **\[TODO: Rerun under the present configuration before quoting numbers.\]**

(sec:hostless)=
# 5 Hostless calls and the transfer of thresholds

(fig:roc)=
:::{astra} outputs.hostless_roc_tiers
:caption: Hostless statistics on the four data sets. Each panel plots the fraction of random positions rejected as hostless against the fraction of real transients kept as hosted, as the threshold is varied: $f_{\rm lb}^{\rm best}$ for SBW (blue) and the smallest $d_{\rm DLR}$ for DLR (orange). Real transients are the usable-host subsets of DC2, OpenUniverse2024 and DES, and all 690 transients of DP2. Filled circles mark the fixed operating points, $f_{\rm lb}^{\rm best} = 0.01$ and $d_{\rm DLR}= 4$. Open diamonds mark the thresholds that maximise Youden’s $J$ on DC2, $f_{\rm lb}^{\rm best} = 0.032$ and $d_{\rm DLR}= 3.2$, applied unchanged to each data set. Numbers are in Table [%s](#tab:hostless).
:::

:::{table} Hostless operating points (Fig. [%s](#fig:roc)). *Kept*: percentage of real transients given a host. *Rej.*: percentage of random positions called hostless. $J$: Youden’s index, kept plus rejected minus one, as a fraction. The first two blocks are the fixed operating points used throughout the paper. *DC2 optimum applied*: $J$ on each data set at the thresholds that maximise $J$ on DC2 ($f_{\rm lb}^{\rm best} = 0.032$, $d_{\rm DLR}= 3.2$). *Own optimum*: the threshold that maximises $J$ on that data set and the $J$ reached. *Random, $P > 0.5$*: percentage of random positions at which some candidate has $P_{\rm SBW}> 0.5$. $N_{\rm real}$ and $N_{\rm random}$ are the numbers of real transients and random positions.
:label: tab:hostless

| Data set         | $N_{\rm real}$ | $N_{\rm random}$ | SBW, $f_{\rm lb}^{\rm best} = 0.01$: Kept | SBW, $f_{\rm lb}^{\rm best} = 0.01$: Rej. | SBW, $f_{\rm lb}^{\rm best} = 0.01$: $J$ | DLR, $d_{\rm DLR}= 4$: Kept | DLR, $d_{\rm DLR}= 4$: Rej. | DLR, $d_{\rm DLR}= 4$: $J$ | DC2 optimum applied: $J_{\rm SBW}$ | DC2 optimum applied: $J_{\rm DLR}$ | Own optimum, SBW: $f_{\rm lb}^{\rm best}$ | Own optimum, SBW: $J$ | Own optimum, DLR: $d_{\rm DLR}$ | Own optimum, DLR: $J$ |
|:-----------------|---------------:|-----------------:|------------------------------------------:|------------------------------------------:|-----------------------------------------:|----------------------------:|----------------------------:|---------------------------:|-----------------------------------:|-----------------------------------:|------------------------------------------:|----------------------:|--------------------------------:|----------------------:|
| DC2              |         30,642 |          319,550 |                                      98.0 |                                      85.6 |                                    0.836 |                        96.7 |                        85.2 |                      0.818 |                              0.852 |                              0.833 |                                     0.032 |                 0.852 |                             3.2 |                 0.833 |
| OpenUniverse2024 |         15,851 |          190,580 |                                      96.3 |                                      91.9 |                                    0.882 |                        97.8 |                        91.6 |                      0.894 |                              0.878 |                              0.895 |                                     0.013 |                 0.884 |                             3.6 |                 0.898 |
| DES-SN5YR        |          1,594 |           16,230 |                                      99.7 |                                      75.8 |                                    0.755 |                        99.6 |                        87.9 |                      0.875 |                              0.824 |                              0.905 |                                     0.133 |                 0.869 |                             2.6 |                 0.910 |
| Rubin DP2        |            690 |            6,900 |                                      85.9 |                                      83.8 |                                    0.697 |                        85.1 |                        83.8 |                      0.688 |                              0.729 |                              0.713 |                                     0.056 |                 0.737 |                             2.3 |                 0.721 |
:::

:::{table} Continuation of [](#tab:hostless).
:enumerated: false

|                       |  DC2 | OpenUniverse2024 | DES-SN5YR | Rubin DP2 |
|:----------------------|-----:|-----------------:|----------:|----------:|
| Random, $P > 0.5$ (%) | 97.0 |             98.5 |      98.0 |      99.7 |
:::

A random position is given a candidate with $P_{\rm SBW}> 0.5$ on 97 to 99.7 per cent of occasions (Table [%s](#tab:hostless)). This is the property noted in Section [2.2](#sec:flb): the probabilities are relative, and they cannot detect the absence of a host. The decision must come from $f_{\rm lb}^{\rm best}$, and Fig. [%s](#fig:roc) compares it with the corresponding DLR decision, a limit on the smallest $d_{\rm DLR}$.

On the two simulations the curves of the two statistics nearly coincide, and so do the fixed operating points. At $f_{\rm lb}^{\rm best} = 0.01$ SBW keeps 98.0 per cent of the DC2 supernovae and rejects 85.6 per cent of the random positions; DLR at $d_{\rm DLR}= 4$ keeps 96.7 and rejects 85.2 per cent. On OpenUniverse2024 SBW keeps 96.3 and rejects 91.9 per cent, and DLR keeps 97.8 and rejects 91.6 per cent. Neither statistic is better: SBW has the higher $J$ on DC2 and DLR on OpenUniverse2024, by 0.02 and 0.01. About one random position in seven on DC2, and one in twelve on the shallower OpenUniverse2024 catalogue, lies close enough to some galaxy to be given a host by either method.

The transfer test asks whether a threshold tuned on DC2 holds elsewhere. Between the simulations it does. The DC2 optima, $f_{\rm lb}^{\rm best} = 0.032$ and $d_{\rm DLR}= 3.2$, applied to OpenUniverse2024 give $J$ within 0.007 and 0.003 of the best that OpenUniverse2024 could achieve with thresholds of its own, and the fixed points are within 0.003 and 0.004.

On real data the optimum moves toward a stricter cut for both statistics, to $f_{\rm lb}^{\rm best} = 0.13$ and $d_{\rm DLR}= 2.6$ on DES and $0.056$ and $2.3$ on DP2. Real supernovae lie closer to their hosts than the simulated ones do: the published DES hosts have a median $d_{\rm DLR}$ of 0.67. A stricter cut therefore rejects more random positions while losing few real transients. The fixed points remain safe in the sense that matters for a cosmology sample, since they keep 99.7 and 99.6 per cent of the DES supernovae, but they are not optimal, and the DC2-tuned thresholds do better than the fixed ones on both real data sets.

DES is also where the two statistics separate. At its fixed point SBW rejects only 75.8 per cent of random positions against 87.9 per cent for DLR, and its optimal threshold is an order of magnitude above 0.01. The light model is the likely cause. The SExtractor `FLUX_RADIUS` includes the point-spread function, so an exponential model built on it is too large for small galaxies and leaves more than one per cent of the model light beyond a random position more often than the Rubin profile fits do. We did not retune the cut. The result is stated as it is: the $f_{\rm lb}$ threshold is sensitive to how well the catalogue’s sizes describe the outer light, and on a catalogue without PSF-corrected profile fits it should be set higher or calibrated on random positions.

On DP2, 14 per cent of the transients are hostless under SBW and 15 per cent under DLR, and the two curves coincide over the range that matters. That fraction is much higher than in DES. The DP2 sample is not a cosmology sample and has had no host-based selection, and we do not interpret the number further.

(sec:real)=
# 6 Agreement with references on real data

(sec:desres)=
## 6.1 DES-SN5YR: the published host

(fig:des)=
:::{astra} outputs.des_agreement_matrix
:caption: SBW and DLR against the published DES-SN host, in the layout of Fig. [%s](#fig:matrix). *Left:* the 1,594 supernovae whose published host is a usable DES DR2 object. Rows are the SBW outcome: $P_{\rm SBW}$ of the published host above 0.5, between 0.05 and 0.5, below 0.05, or a hostless call. Columns are the DLR outcome: the published host chosen, another object chosen, or a hostless call. *Right:* the 16,230 random positions. The published host is a DLR assignment made by DES on deeper images, so this figure shows agreement, not recovery.
:::

Figure [%s](#fig:des) repeats the cross-tabulation of Fig. [%s](#fig:matrix) with the published DES-SN host as the reference. Of the 1,594 supernovae with a usable published host, the published host is in the SBW credible set for all but one, 99.94 per cent \[99.84, 99.98\], and has $P_{\rm SBW}> 0.5$ for 1,583. The mean probability given to it is 99.04 per cent. Our DLR, computed on DR2 shapes, chooses the published host for 1,584, or 99.37 per cent \[99.14, 99.54\]; it chooses another object for 3 and makes a hostless call for 7. SBW calls 5 supernovae hostless, and DLR calls all 5 hostless too. The DLR host is in the SBW credible set for 99.56 per cent.

DES published a second candidate host for some supernovae. Of the 7 hosted supernovae whose most probable SBW candidate is not the published host, that candidate is the published second host for 6. For DLR the count is 2 of 3. The few differences are therefore mostly cases that DES itself flagged as ambiguous.

The catalogue is again the larger effect. Of the 1,623 supernovae, 14 have a published host with no DR2 object within $1^{\prime\prime}$, and for 15 more the DR2 object is classified as a point source and removed. Those 29 supernovae, 1.8 per cent of the sample, cannot be associated correctly by either method, and over the whole sample the published host is in the SBW credible set for 98.15 per cent and is the DLR choice for 97.60 per cent. Inspection of cutouts shows faint hosts that DR2 classifies as stars, and knots or companions that the deep supernova-field coadds separate and DR2 merges or misses.

The result does not depend on band or light model. In each of $g$, $r$, $i$ and $z$, and for each of the three light models of Section [4.6](#sec:models), the published host is in the credible set for at least 99.87 per cent of the 1,594 supernovae. The models differ only in their hostless calls: none with the $n = 4$ profile, 0.3 to 0.5 per cent with the exponential, and 2.3 per cent with the Gaussian.

(sec:dp2res)=
## 6.2 Rubin DP2: no reference

(fig:dp2)=
:::{astra} outputs.dp2_agreement_matrix
:caption: SBW against DLR on the 690 DP2 transients, for which no reference host exists. *(a)* Rows are the SBW outcome scored against the DLR host: $P_{\rm SBW}$ of the DLR host above 0.5, between 0.05 and 0.5, below 0.05, or an SBW hostless call; columns are whether DLR assigns a host. Where DLR assigns none the first three rows merge into one cell. *(b)* The two-by-two table of hosted and hostless calls. *(c)* The same for the 6,900 random positions, where a hostless call is correct.
:::

(fig:dp2bands)=
:::{astra} outputs.dp2_band_consistency
:caption: Stability of the association on DP2 across bands and light models, 690 transients. *(a)* Fraction of transients, hosted in both bands, whose host differs from the $r$-band host, for the SBW most probable candidate with each light model (blue) and for DLR (orange). *(b)* The SBW and DLR outcomes of Fig. [%s](#fig:dp2) recomputed in each band with the exponential model. *(c)* Fraction of transients called hostless per band by SBW with each light model and by DLR. *(d)* Fraction of transients, hosted under both light models, for which two light models give the same most probable candidate. This figure concerns the most probable candidate because it asks whether the answer moves, not whether it is right.
:::

DP2 is the catalogue the method was written for, and it is the one data set here with no reference. The test is whether SBW and DLR, which use different information, reach the same host (Fig. [%s](#fig:dp2)).

They do. DLR assigns a host to 587 of the 690 transients, and that host is in the SBW credible set for 582 of them, 99.15 per cent, with $P_{\rm SBW}> 0.5$ for 579. The mean probability SBW gives the DLR host is 98.70 per cent. Both methods call 92 transients hostless, 13.3 per cent. They differ on 18 transients. For 2, both assign a host and SBW excludes the DLR host. For 5, SBW makes a hostless call where DLR does not; these lie at $d_{\rm DLR}$ between 2.5 and 3.9, inside the DLR limit and just outside the SBW one. For 11, DLR makes a hostless call where SBW does not; in the cutouts of Appendix [F](#app:galleries) these lie at $d_{\rm DLR}$ from 4.2 to 25, and six of them are transients near the centre of a faint compact galaxy, with half or more of the fitted model’s light outside their position, whose PSF-subtracted moment ellipse is very small.

SBW is as decisive on real data as on the simulations. For the transients it hosts, the probability of the most probable candidate has a median indistinguishable from one and exceeds 0.9 for 99.0 per cent; the corresponding figure on DC2 is 97.6 per cent (Fig. [%s](#fig:ptop)).

Figure [%s](#fig:dp2bands) shows how stable the result is. From $g$ to $y$ the most probable SBW host differs from the $r$-band one for 0.3 per cent of the transients hosted in both bands, and for 1.7 per cent in $u$. DLR is somewhat less stable, with 0.4 to 1.4 per cent from $g$ to $y$ and 2.7 per cent in $u$. The larger difference is in the hostless calls. The SBW call changes relative to $r$ for at most 1.0 per cent of transients from $g$ to $y$, because the MultiProFit shape is shared by all bands and only the flux changes. The DLR call changes for 2 to 12 per cent, because its moment ellipse is measured separately in each band and shrinks where the galaxy is faint. In $u$, 40 per cent of the transients are hostless under SBW and 56 per cent under DLR, for lack of flux. Between light models the most probable host is the same for all 591 transients hosted under both the exponential and the free-index Sérsic fit, and for 99.8 per cent of those hosted under the exponential and the Gaussian; the models differ in how many transients they call hostless, 10.6 per cent for the Sérsic fit, 14.1 per cent for the exponential and 19.3 per cent for the Gaussian.

At the random positions the two methods reject 83.8 per cent each (Section [5](#sec:hostless)).

(sec:discussion)=
# 7 Discussion

## 7.1 What the probabilities are for

On the simulation whose transients were placed the way SBW assumes, with hosts that the light model describes, the probabilities are calibrated over three decades. On the simulation whose hosts the light model describes badly they are too sharp, and a light model that matches restores the calibration. The method does what it claims, and its calibration is a statement about the light model, which can be checked. For a Rubin analysis the practical consequences are two. The mean probability of the true host, 97.6 to 98.6 per cent on usable hosts, is the recovery rate to expect if a single host must be chosen. And the credible set at 0.05 identifies the few per cent of transients with two plausible hosts, for which an analysis can carry both redshifts, apply a cut, or request a spectrum, at a cost in set size of 1.5 to 4 per cent. DLR offers nothing equivalent without a second statistic.

## 7.2 Where hosts are lost

The association rule is not where hosts are lost. On the usable-host subsets the true host is outside the SBW credible set for 1.0 per cent of supernovae on either simulation, and SBW assigns a host while excluding the true one for 1.0 per cent on DC2 and 0.15 per cent on OpenUniverse2024. The DC2 figure is dominated by supernovae placed in untruncated bulge wings that no real sample contains. Against that, the true host is missing from the candidate list for 4 per cent of detectable supernovae on DC2, 17 per cent on OpenUniverse2024 and 1.8 per cent on DES. Those missing hosts supply 58 per cent of the contamination of the SBW-hosted sample on DC2 and 97 per cent on OpenUniverse2024.

Missing hosts have two sources. One is depth, about which an association method can do nothing except decline to assign a host, which both methods do for two thirds of the supernovae whose host is absent from the DC2 catalogue and 60 per cent on OpenUniverse2024. The other is the point-source cut. Compact faint galaxies fall below an extendedness of 0.5, and the appendix on DELIGHT shows the same objects under real DP2 transients. A hard cut at 0.5 is the convention [@gupta2016], but @gagliano2021 deliberately removed only objects classified as stars with more than 80 per cent probability, on the argument that losing a true host costs more than keeping a star, and @dey2019 note that the point-source class of the Legacy Surveys contains compact galaxies. Our test without the cut supports the lenient choice for faint hosts: on OpenUniverse2024 it recovers 3.5 per cent of the sample at no cost in contamination. Because SBW is a ratio of surface brightnesses, a star-galaxy probability could enter it directly as a prior weight on each candidate in place of a cut. We have not tested that.

## 7.3 Thresholds

The two hostless statistics perform alike wherever the catalogue’s fitted sizes are good, and the simulations support using thresholds fixed in advance: values tuned on DC2 cost less than 0.01 in $J$ on OpenUniverse2024. Real transients sit closer to their hosts than simulated ones, so on real data the fixed thresholds are conservative, keeping nearly every real transient at the price of accepting more chance alignments. Whether that is the right trade depends on the use. A cosmology sample that requires a host redshift is better served by a stricter cut and a hostless class that is followed up than by a wrong redshift. The DES result adds a warning specific to SBW: $f_{\rm lb}$ is computed from the light model’s outer profile, and when the catalogue’s sizes are inflated the statistic loses power. On such a catalogue it should be calibrated against random positions, as in Fig. [%s](#fig:roc), and not taken from this paper.

## 7.4 Limits of this test

*The simulations.* DC2 hosts are too massive and its supernovae extend too far; OpenUniverse2024 hosts are too faint and its images too shallow. The truth lies between, and the two bracket the population-averaged numbers: contamination of an SBW-hosted sample between 2.3 and 5.4 per cent. Neither simulation is a forecast for Rubin. Both place supernovae by surface brightness, which is the assumption SBW makes. A population that does not trace the light of the band used, such as transients tied to a galaxy’s outskirts or to its nucleus, would be associated less well than these numbers suggest, and we have no test of that.

*The references.* The DES reference is a DLR assignment, so agreement of our DLR with it is partly agreement of a method with itself, and the sample is one of spectroscopically confirmed or photometrically selected Type Ia supernovae with host redshifts, which removes hard cases. DP2 has no reference at all. Agreement of two methods does not show that either is right; it shows that the choice between them does not change the answer for 97 per cent of that sample.

*The light models.* Every result uses catalogue parameters. `sbw_host` can also evaluate SBW on deblended image stamps, which would remove the dependence on a parametric fit and on its wings. That form was not tested, because the images of the two simulations were not available in the form required at the scale of this analysis.

*Cosmology.* We have not propagated wrong hosts to redshifts and distances. @qu2024 did so for DES with a mismatch rate of 1.7 per cent and found a negligible shift in $w$. The real-miss rates measured here for SBW are below that figure. The catalogue-driven contamination, 1.3 per cent of hosted supernovae on DC2 and 5.3 per cent on OpenUniverse2024, is comparable to it or well above it, is common to both methods, and consists of supernovae with faint or compact hosts that are assigned a brighter neighbour, which is the population for which a wrong host means a wrong, usually lower, redshift. That propagation is the natural next step.

:::{table} Summary by data set. Unless stated, rows are percentages of $N_{\rm usable}$, the transients whose true or reference host is a usable catalogue object; for DP2, which has no reference, the reference is the DLR host and percentages are of all 690 transients, except the credible-set row, which is of the 587 transients to which DLR assigns a host. *Mean $P_{\rm SBW}$(reference)*: mean probability SBW gives the reference host, with its standard error. The next four rows partition the transients by the SBW outcome: $P_{\rm SBW}$ of the reference host above 0.5, between 0.05 and 0.5, below 0.05, or an SBW hostless call ($f_{\rm lb}^{\rm best} < 0.01$), which takes precedence. *Reference in SBW credible set*: $P_{\rm SBW}({\rm reference}) \ge 0.05$, whatever the hostless call, with its 68 per cent Wilson interval. *DLR = reference*: the DLR choice is the reference host. *DLR hostless*: no candidate with $d_{\rm DLR}\le 4$. *DLR host in SBW credible set*: of all transients in the denominator, counting a DLR hostless call as not in the set. *Random positions rejected*: percentage of the $N_{\rm random}$ random positions called hostless by each method. *Calibration error*: per supernova, as defined in Fig. [%s](#fig:reliability), computed on $N_{\rm cal}$ supernovae.
:label: tab:summary

|                                             |      DC2 (DP0.2) | OpenUniverse2024 |        DES-SN5YR | Rubin DP2 |
|:--------------------------------------------|-----------------:|-----------------:|-----------------:|----------:|
| reference                                   |       truth host |       truth host |   published host |  DLR host |
| $N_{\rm sample}$                            |           31,955 |           19,058 |            1,623 |       690 |
| $N_{\rm in\ table}$                         |           30,806 |           17,033 |            1,609 |           |
| $N_{\rm usable}$                            |           30,642 |           15,851 |            1,594 |           |
| mean $P_{\rm SBW}$(reference)               | $97.63 \pm 0.07$ | $98.64 \pm 0.08$ | $99.04 \pm 0.14$ |     98.70 |
| $P_{\rm SBW}$(reference) $> 0.5$            |            95.98 |            95.92 |            99.31 |     83.91 |
| $0.05 \le P_{\rm SBW}$(reference) $\le 0.5$ |             1.04 |             0.21 |             0.38 |      0.14 |
| $P_{\rm SBW}$(reference) $< 0.05$           |             0.96 |             0.15 |             0.00 |      0.29 |
| SBW hostless                                |             2.02 |             3.72 |             0.31 |     14.06 |
| reference in SBW credible set               |            99.01 |            99.05 |            99.94 |     99.15 |
|                                             | \[98.95, 99.06\] | \[98.97, 99.12\] | \[99.84, 99.98\] |           |
| DLR = reference                             |            92.36 |            97.04 |            99.37 |           |
|                                             | \[92.21, 92.51\] | \[96.90, 97.17\] | \[99.14, 99.54\] |           |
| DLR hostless                                |             3.35 |             2.18 |             0.44 |     14.93 |
| DLR host in SBW credible set                |            95.48 |            96.74 |            99.56 |     84.35 |
| random positions rejected, SBW              |            85.62 |            91.91 |            75.77 |     83.80 |
| random positions rejected, DLR              |            85.18 |            91.62 |            87.90 |     83.75 |
| $N_{\rm random}$                            |          319,550 |          190,580 |           16,230 |     6,900 |
| calibration error                           |            0.023 |            0.003 |            0.012 |           |
| $N_{\rm cal}$                               |           30,023 |           15,261 |            1,589 |           |
:::

(sec:summary)=
# 8 Summary

We tested surface-brightness-weighted host association on two simulations and two real data sets with one configuration fixed in advance. Table [%s](#tab:summary) collects the numbers. The main results are these.

1.  Among supernovae whose true host is a usable catalogue object, SBW keeps the true host in its credible set ($P_{\rm SBW}\ge 0.05$) for 99.0 per cent on both simulations and gives it a mean probability of 97.6 and 98.6 per cent. DLR on the same candidates chooses the true host for 92.4 and 97.0 per cent. Supernovae for which SBW fails are, with few exceptions, ones for which DLR fails too.

2.  The SBW probabilities are calibrated when the light model matches the hosts and too sharp when it does not. An exponential model is calibrated on the disc-dominated simulation and an $n = 4$ model on the bulge-dominated one.

3.  Counting every detectable supernova, the contamination of the hosted sample is 2.3 per cent for SBW and 5.6 per cent for DLR on DC2, and 5.4 and 5.9 per cent on OpenUniverse2024. Most of the SBW contamination, and nearly all of it on OpenUniverse2024, comes from true hosts that are absent from the catalogue or removed as point sources.

4.  A credible set at 0.05 has a mean size of 1.015 to 1.040 candidates, and it flags the ambiguous cases that a single choice hides.

5.  The fraction of the most probable candidate’s light beyond the transient separates real transients from random positions as well as $d_{\rm DLR}$ does on the Rubin-processed data sets. The probabilities themselves cannot detect a hostless transient. Thresholds transfer between simulations; on real data stricter thresholds are better; on DES, where sizes are not PSF-corrected, the SBW statistic is weaker than $d_{\rm DLR}$.

6.  On DES the published host is in the SBW credible set for 99.94 per cent of the supernovae whose host is usable. On DP2 the DLR host is in it for 99.15 per cent of the transients to which DLR assigns a host, and the SBW host is stable across bands and light models.

# Acknowledgements

The analysis in this paper was carried out in large part by Claude, an AI model made by Anthropic (most recently Claude Fable 5.2), working through the Claude Code tool under the direction of the author. Claude was instrumental at every stage: it wrote the analysis code, specified and ran the pipeline on the simulations and the real data, including the runs at NERSC, found and corrected errors in catalogue conventions and in its own earlier results, produced the figures and tables, checked the numbers quoted in the text against the recorded outputs, and wrote the first draft of this manuscript. The author set the questions, made the methodological choices recorded in Table [%s](#tab:config), and is responsible for the content.

**\[TODO: Remaining acknowledgements: Y.-J. Kang for the DELIGHT predictions on the deep-drilling-field transients; the working group that assembled the DP2 candidate samples; DESC, OpenUniverse, DES and Rubin data acknowledgements; NERSC allocation m1727.\]** The analysis was specified and run as a Lightcone project (Appendix [G](#app:repro)).

(app:delight)=
# Appendix A. Comparison with DELIGHT on the DP2 deep-drilling fields

DELIGHT [@forster2022] is a convolutional network that predicts the position of a transient’s host from multi-resolution images. It was trained on hosts selected by eye and always returns a position; it has no hostless class. Y.-J. Kang ran it on the transients of the four Rubin deep-drilling fields selected from DP2 with ParSNIP (private communication), using archival Legacy Surveys and Pan-STARRS cutouts, and supplied both the network’s position and the position of the SExtractor source associated with it, which we call DELIGHT-SEx. This is the only sample for which a third, image-based method is available on Rubin data, and we compare SBW and DLR with it here. It is an appendix and not a section because the sample is not a supernova sample.

## A.1 The sample

The ParSNIP selection contains 7,823 transients. For 74 per cent of them the pre-survey Legacy Surveys DR10 catalogue [@dey2019] has a point source within $1^{\prime\prime}$ of the transient. We remove a transient when that source is a star by Gaia astrometry [@gaiadr3], with parallax signal-to-noise above 3 or proper-motion signal-to-noise above 5, which removes 3,647, or when it is a point source with the mid-infrared colour of an active nucleus, $W1 - W2 \ge 0.8$ [@stern2012], which removes 1,575 more. The cleaned sample has 2,601 transients. The association chain of Section [2](#sec:method) was run on it with the baseline configuration. A DELIGHT or DELIGHT-SEx position is matched to the nearest DP2 object within $1^{\prime\prime}$, drawn from all objects before the candidate cuts; a position with no object within $1^{\prime\prime}$ counts as hostless for that method. At $1^{\prime\prime}$, 83.3 per cent of DELIGHT positions have a match, and at $3^{\prime\prime}$, 96.2 per cent. The median separation between a transient and its DELIGHT position is $0.54^{\prime\prime}$.

## A.2 Results

(fig:delight)=
:::{astra} outputs.dp2_cross_method_matrix
:caption: SBW, DLR and DELIGHT on the 2,601 cleaned deep-drilling-field transients. *First three panels:* for each pair of methods, the two-by-two table of hosted and hostless calls, with the cell in which both assign a host divided into agreement and disagreement. For the two pairs involving SBW, agreement means that the other method’s host is in the SBW credible set ($P_{\rm SBW}\ge 0.05$); for DLR against DELIGHT it means the same object. The agreement among transients hosted by both is given in Table [%s](#tab:delight). *Right:* the SBW outcome for the DELIGHT object, over the 2,167 transients whose DELIGHT position matched a DP2 object: $P_{\rm SBW}$ above 0.5, between 0.05 and 0.5, below 0.05, or an SBW hostless call.
:::

:::{table} Pairwise comparison of four host assignments on the 2,601 cleaned deep-drilling-field transients. For a pair A–B: *Agree*: both assign a host and they agree (for pairs with SBW as A, the host of B has $P_{\rm SBW}\ge 0.05$; otherwise the same DP2 object); *Differ*: both assign a host and they do not agree; *A only*: A assigns a host and B does not; *B only*: the reverse; *Neither*: both hostless. These five columns are counts of transients and sum to 2,601. *Agree, both hosted*: Agree as a percentage of Agree plus Differ. DELIGHT-SEx is the SExtractor source associated with the DELIGHT prediction.
:label: tab:delight

| Pair A–B            | Agree | Differ | A only | B only | Neither | Agree, both hosted |
|:--------------------|------:|-------:|-------:|-------:|--------:|-------------------:|
| SBW–DLR             | 1,829 |      7 |    160 |     37 |     568 |              99.6% |
| SBW–DELIGHT         | 1,427 |    274 |    295 |    466 |     139 |              83.9% |
| SBW–DELIGHT-SEx     | 1,599 |    341 |     56 |    575 |      30 |              82.4% |
| DLR–DELIGHT         | 1,411 |    188 |    274 |    568 |     160 |              88.2% |
| DLR–DELIGHT-SEx     | 1,584 |    239 |     50 |    692 |      36 |              86.9% |
| DELIGHT–DELIGHT-SEx | 2,102 |     42 |     23 |    371 |      63 |              98.0% |
:::

Figure [%s](#fig:delight) and Table [%s](#tab:delight) give the comparison. SBW calls 23.3 per cent of these transients hostless and DLR 28.0 per cent; a DELIGHT position has no DP2 object for 16.7 per cent, and a DELIGHT-SEx position for 3.3 per cent. SBW and DLR agree for 99.6 per cent of the transients they both host, as on the supernova sample of Section [6.2](#sec:dp2res). Each agrees with DELIGHT for a smaller fraction, 83.9 per cent for SBW and 88.2 per cent for DLR.

The disagreement with DELIGHT has one main cause, visible in the right panel of Fig. [%s](#fig:delight) and in the cutouts of Fig. [%s](#fig:gallerydelight). Of the 2,167 DELIGHT positions that match a DP2 object, 645 match an object that the point-source cut removes. DELIGHT marks a compact source directly under the transient. SBW and DLR, having discarded that source as a point source, either call the transient hostless, which accounts for most of the 466 transients that DELIGHT hosts and SBW does not, or assign a larger, more diffuse neighbour whose model extends over the position. Where the DELIGHT object survives the cut, SBW gives it a probability above 0.5 in the large majority of cases: 65.5 per cent of all matched DELIGHT objects have $P_{\rm SBW}> 0.5$, and only 0.4 per cent fall between 0.05 and 0.5.

What those compact sources are is not settled by this comparison. They survived the removal of Gaia stars and of sources with active-nucleus colours. They may be compact hosts, nuclear transients, unresolved active nuclei below the WISE limit, or, in the DP2 coadds, the transient itself. For the first of these the point-source cut is wrong and DELIGHT is right, and the simulations of Section [4](#sec:truth) say that such hosts exist in numbers. The other large group is the 434 transients whose DELIGHT position falls on no DP2 object. An inspection during the analysis found that these are mostly predictions displaced by $1.5^{\prime\prime}$ to $3^{\prime\prime}$ from a transient that itself sits on a catalogue object; that inspection is not one of the recorded outputs.

(fig:gallerydelight)=
:::{astra} outputs.dp2_delight_gallery
:caption: Twelve deep-drilling-field transients, drawn at random with a fixed seed from the 282 for which SBW and DELIGHT both assign a host and the most probable SBW candidate is not the DELIGHT object. DP2 $r$-band coadd cutouts, $30^{\prime\prime}$ on a side, north up and east left. Red cross: transient. Solid blue circle and ellipse: the most probable SBW candidate and its half-light ellipse. Faded blue: the other members of the SBW credible set, each with its probability. Orange square and dashed ellipse: the DLR host and its moment ellipse. Purple star: the DELIGHT position. Green triangle: the DELIGHT-SEx position. Ellipses are drawn at four times their axes. Above each panel: $P_{\rm SBW}$ of the most probable candidate, the SBW probability of the DELIGHT object (“none” where it matched no DP2 object), $f_{\rm lb}^{\rm best}$, and the distance of the DELIGHT position from the transient.
:::

(app:sims)=
# Appendix B. Two properties of the simulations

## B.1 DC2 supernovae are on the mirror image of their host

(fig:mirror)=
:::{astra} outputs.dp02_pa_mirror
:caption: DC2 placed its supernovae on the mirror image of each rendered host. *Left:* for 609 elongated hosts (axis ratio below 0.5 in truth and in the measured moments) with the supernova beyond one half-light radius, the distribution of the angle between the supernova offset and the host major axis, taking the major axis from the pipeline moments of the rendered galaxy (orange), from the mirrored moments (blue), and from the truth catalogue (dotted). The legend gives the mean of $\cos 2\Delta$ for each. *Right:* six examples. Dotted ellipse: the truth ellipse at the truth position angle. Orange: the ellipse measured on the image. Red cross: the supernova. Panel titles give the truth half-light radius and axis ratio of the host.
:::

The supernova offsets in DC2 are aligned with the host major axis as recorded in the truth catalogue, and uncorrelated with the major axis of the galaxy as it appears in the image (Fig. [%s](#fig:mirror)). For 609 elongated hosts with a supernova beyond one half-light radius, the mean of $\cos 2\Delta$, where $\Delta$ is the angle between the supernova offset and the major axis, is 0.54 against the truth position angle and 0.07 against the position angle measured from the image moments. Against the mirror image of the measured position angle it is 0.52. The measured and truth position angles sum to zero with a median absolute residual of $1.0^{\circ}$, while their difference has a median absolute value of $43^{\circ}$. The galaxies were rendered at the negative of the position angle used to place the supernovae.

For association this costs little, because both methods use the rendered image and an elongated host is no harder to find than a round one. It does mean that a supernova in DC2 does not sit on its host’s light in the way the surface-brightness assumption supposes, which works against SBW, and that any analysis relating DC2 supernova offsets to measured host shapes must mirror one of them. OpenUniverse2024 has no such error: for 93,864 elongated hosts there the mean of $\cos 2\Delta$ is $0.306 \pm 0.002$ against the truth position angle and $0.000 \pm 0.002$ against its mirror, and against the major axis measured from the image, for the 45,660 with a matched object, it is $0.177 \pm 0.003$ and $-0.004 \pm 0.003$.

## B.2 Failures against offset in half-light radii

(fig:offsets)=
:::{astra} outputs.dp02_offset_diagnostic
:caption: Failure rates against the offset of the supernova from its host in units of the host’s truth half-light radius, on the usable-host subsets. *Upper block:* DC2. *Lower block:* OpenUniverse2024. In each block the top row is bulge-dominated hosts and the middle row disc-dominated hosts; the three columns measure the elliptical offset in units of the bulge radius, the disc radius and the radius of the dominant component. Curves: the true host is not in the SBW credible set (blue), the DLR host is not the true host, which includes DLR hostless calls (orange), both of these (black), and SBW calls the supernova hostless (dotted). The bottom row gives the number of supernovae per bin for bulge-dominated (brown) and disc-dominated (blue) hosts. The sample ends at three half-light radii of the dominant component by construction. *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_offset_diagnostic
:caption: Continuation of [Figure %s](#fig:offsets): OpenUniverse2024.
:::

Figure [%s](#fig:offsets) shows why the sample is cut at three half-light radii. Every failure rate is flat and close to zero out to about one and a half half-light radii of the dominant component and then rises, steeply for the bulge-dominated hosts of DC2, where the DLR failure rate reaches 40 per cent at three half-light radii. In an earlier version of the sample without the cut, the rise continued to a plateau far outside the galaxy, populated by supernovae drawn from the untruncated $n = 4$ wings. Both simulations show the rise, and both show that DLR fails first.

(app:conventions)=
# Appendix C. Catalogue conventions

Several catalogue columns do not mean what their names suggest, and an association built on them inherits the error silently. We record the conventions the adapters use.

*DP0.2 and OpenUniverse2024.* The CModel radii `bdReB` and `bdReD` are determinant radii, $\sqrt{ab}$ of the half-light ellipse, in pixels of $0.2^{\prime\prime}$; the semi-major axis is the radius divided by $\sqrt{q}$. The CModel ellipticity column `bdE1` is unusable in the DP0.2 processing, so the axis ratio and orientation are taken from the adaptive second moments with the PSF moments subtracted, reverting to the raw moments where the subtraction is not positive definite. The moments are in the tract pixel frame, with $x$ toward west and $y$ toward north. No bulge fraction is exported, so a composite bulge-plus-disc model cannot be built; the exponential model uses the disc radius with the total CModel flux, and the $n = 4$ model the bulge radius with the same flux. A candidate lacking a finite radius or flux for the model in use is dropped and never given a substitute radius.

*DP2.* The MultiProFit fits are Gaussian mixtures. The catalogue `reff` of a fit is the scale parameter of the mixture; the half-light radius of the fitted model is $1.386$ times larger for the exponential fit. Shapes are taken from the covariance parameters `reff_x`, `reff_y` and `rho`, which are in the tract pixel frame; the `theta` column has the opposite sense and is not used. SBW evaluates the mixture itself, whose wings are Gaussian, not an analytic exponential.

*DES DR2.* `THETA_J2000` is measured east of north. We verified this on $r$-band cutouts of 40 large elongated galaxies: the residual between the position angle of the image moments and `THETA_J2000` has a mean $\cos 2\delta$ of 0.93 and a median absolute value of $3.7^{\circ}$, against $-0.10$ and $55^{\circ}$ for the opposite sign. `FLUX_RADIUS` is a circular half-light radius that includes the PSF and is taken as the determinant radius of the half-light ellipse.

(app:figures)=
# Appendix D. Supporting figures

(fig:credible)=
:::{astra} outputs.dp02_credible_set
:caption: SBW credible sets on DC2 (top) and OpenUniverse2024 (bottom). *(a)* Against the threshold $t$ that defines the set (candidates with $P_{\rm SBW}> t$): the fraction of supernovae whose true host is in the set, on the usable-host subset (solid) and on the whole sample (dashed), and the mean number of candidates in the set (dotted, right axis). Vertical lines mark $t = 0.01$ and $0.05$. *(b)* Coverage against mean set size as $t$ varies (line), with $t = 0.01$, $t = 0.05$ and the knee of the curve marked, and the coverage of the one, two and three most probable candidates (diamonds). *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_credible_set
:caption: Continuation of [Figure %s](#fig:credible): OpenUniverse2024.
:::

(fig:calprofile)=
:::{astra} outputs.dp02_calibration_by_profile
:caption: Reliability of $P_{\rm SBW}$ for the three light models of Table [%s](#tab:profiles), in the manner of the left panels of Fig. [%s](#fig:reliability). *Top:* DC2. *Bottom:* OpenUniverse2024. Left to right: exponential, de Vaucouleurs, Gaussian. The model whose profile matches the dominant host population lies on the one-to-one line: de Vaucouleurs on DC2, exponential on OpenUniverse2024. *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_calibration_by_profile
:caption: Continuation of [Figure %s](#fig:calprofile): OpenUniverse2024.
:::

(fig:bands)=
:::{astra} outputs.dp02_band_dependence
:caption: Dependence on band, for supernovae whose true host has a usable light model in all six bands. *Left:* DC2, 30,230 supernovae. *Right:* OpenUniverse2024, 11,034. Blue: mean $P_{\rm SBW}$ of the true host (solid) and the fraction with the true host in the credible set (dashed). Orange: fraction for which DLR chooses the true host. Grey: fraction for which the DLR host is in the SBW credible set. *Lower panels:* fraction whose most probable SBW candidate differs from the $r$-band one. *Each panel is a separate output with its own provenance. This one is DC2; the others follow.*
:::

:::{astra} outputs.ou24_band_dependence
:caption: Continuation of [Figure %s](#fig:bands): OpenUniverse2024.
:::

(fig:recoveryvs)=
:::{astra} outputs.dp02_recovery_vs_separation
:caption: Recovery on the usable-host subsets against the angular separation of the supernova from its host (top), the true host magnitude (middle) and redshift (bottom). *Left:* DC2. *Right:* OpenUniverse2024. Blue: mean $P_{\rm SBW}$ of the true host (solid) and the fraction with the true host in the credible set (dashed). Orange: fraction for which DLR chooses the true host. Dotted: fraction for which the DLR host is in the SBW credible set. Bands are 68 per cent intervals. The lower part of each panel gives the number of supernovae per bin. *Each panel is a separate output with its own provenance. This one is DC2, against separation; the others follow.*
:::

:::{astra} outputs.ou24_recovery_vs_separation
:caption: Continuation of [Figure %s](#fig:recoveryvs): OpenUniverse2024, against separation.
:::

:::{astra} outputs.dp02_recovery_vs_host_mag
:caption: Continuation of [Figure %s](#fig:recoveryvs): DC2, against host magnitude.
:::

:::{astra} outputs.ou24_recovery_vs_host_mag
:caption: Continuation of [Figure %s](#fig:recoveryvs): OpenUniverse2024, against host magnitude.
:::

:::{astra} outputs.dp02_recovery_vs_redshift
:caption: Continuation of [Figure %s](#fig:recoveryvs): DC2, against redshift.
:::

:::{astra} outputs.ou24_recovery_vs_redshift
:caption: Continuation of [Figure %s](#fig:recoveryvs): OpenUniverse2024, against redshift.
:::

(fig:ddlr)=
:::{astra} outputs.dp02_agreement_vs_ddlr
:caption: Agreement against $d_{\rm DLR}$ on the DC2 usable-host subset. *Left:* against the $d_{\rm DLR}$ of the true host. *Right:* against the smallest $d_{\rm DLR}$ among the candidates. Grey: fraction for which the DLR host is in the SBW credible set. Blue: mean $P_{\rm SBW}$ of the true host. Orange: fraction for which DLR chooses the true host. DLR assigns no host beyond $d_{\rm DLR}= 4$ (dotted line), so the grey and orange curves fall to zero there by construction, while SBW continues to hold the true host.
:::

(fig:ptop)=
:::{astra} outputs.dp2_p_top_host
:caption: How decisive SBW is on real data. *(a)* Distribution of the probability of the most probable candidate, for the DP2 transients to which SBW assigns a host (blue), the DP2 random positions to which it assigns one (grey) and the DC2 supernovae to which it assigns one (dashed); the legend gives the number in each group. *(b)* Mean size of the credible set against its threshold for the same three groups; the vertical line marks the knee of the DC2 coverage curve.
:::

Figures [%s](#fig:credible) to [%s](#fig:ptop) support statements made in Sections [4](#sec:truth) and [6](#sec:real).

(app:extnone)=
# Appendix E. Without the point-source cut

:::{table} Effect of removing the point-source cut on the two simulations. Each cell gives the value with the cut (the baseline) followed by the value without it. *Not in table*: number of sample supernovae whose true host is not a usable candidate. *Hosted* and *Recovered*: percentages of the sample to which the method assigns a host, and for which it recovers the true host. *Real miss* and *Not in table, wrong host*: percentages of the hosted supernovae with a wrong host although the true host was available, and with a wrong host because it was not. *Contamination*: their sum. *Random rejected*: percentage of random positions called hostless.
:label: tab:extnone

| Simulation       | Method |  Not in table |        Hosted |     Recovered |   Real miss | Not in table, wrong host | Contamination | Random rejected |
|:-----------------|:-------|--------------:|--------------:|--------------:|------------:|-------------------------:|--------------:|----------------:|
| DC2              | SBW    | 1,313 / 1,247 | 95.20 / 95.35 | 93.04 / 93.12 | 0.96 / 1.01 |              1.31 / 1.32 |   2.27 / 2.33 |     85.6 / 85.0 |
| DC2              | DLR    | 1,313 / 1,247 | 93.86 / 94.20 | 88.57 / 88.68 | 4.38 / 4.59 |              1.26 / 1.27 |   5.64 / 5.86 |     85.2 / 81.9 |
| OpenUniverse2024 | SBW    | 3,207 / 2,238 | 84.53 / 88.26 | 79.96 / 83.49 | 0.14 / 0.24 |              5.27 / 5.17 |   5.41 / 5.40 |     91.9 / 90.4 |
| OpenUniverse2024 | DLR    | 3,207 / 2,238 | 85.74 / 91.25 | 80.71 / 85.57 | 0.75 / 1.05 |              5.12 / 5.18 |   5.87 / 6.22 |     91.6 / 89.2 |
:::

Table [%s](#tab:extnone) repeats the placement accounting of Section [4.1](#sec:placement) with the first candidate cut removed, so that objects classified as point sources remain candidates. On OpenUniverse2024 this returns 969 true hosts to the candidate list. SBW recovers the true host for 3.5 per cent more of the sample and its contamination is unchanged; DLR recovers 4.9 per cent more and its contamination rises by 0.35 percentage points. The price is paid at the random positions, where stars now act as hosts: the fraction rejected falls by 1.5 percentage points for SBW and 2.4 for DLR. On DC2, whose hosts are bright and extended, the cut removes only 71 hosts and removing it changes little except the DLR rejection of random positions, which falls by 3.3 percentage points. In both simulations SBW is the less affected, because a star’s light model is compact and contributes little surface brightness away from its centre, while its moment ellipse still attracts DLR.

(app:galleries)=
# Appendix F. Cutouts

(fig:gallerydc2)=
:::{astra} outputs.dp02_disagreement_gallery
:caption: Twelve DC2 supernovae, drawn at random with a fixed seed from the 304 in the sample whose true host is a usable candidate and is excluded by SBW ($P_{\rm SBW}< 0.05$). DP0.2 $r$-band coadd cutouts, $30^{\prime\prime}$ on a side, north up and east left. Red cross: supernova. Grey plus: position of the true host. Black diamond and grey hexagon: the catalogue objects that the two truth matchers assign to the host. Solid blue circle: the most probable SBW candidate. Faded blue circles: other members of the credible set with their probabilities. Orange square: the DLR host. In nearly every panel the supernova lies on a compact object several arcseconds from a larger true host, and both methods choose the compact object. Above each panel: $P_{\rm SBW}$ of the true host and of the most probable candidate, whether SBW keeps the supernova as hosted, the smallest $d_{\rm DLR}$, and the separation of the supernova from its true host. *The web figure is the first page of the file; the panel described here is page 2 of the PDF, which is linked under Provenance.*
:::

(fig:gallerydp2)=
:::{astra} outputs.dp2_disagreement_gallery
:caption: DP2 transients on which SBW and DLR differ. *Top row and first panel of the second:* the three transients for which both assign a host and the most probable SBW candidate is not the DLR host, followed by the five that SBW calls hostless and DLR does not. *Remaining panels:* four of the eleven that DLR calls hostless and SBW does not. Symbols as in Fig. [%s](#fig:gallerydelight), with a green triangle for the most probable SBW candidate in another band where it differs. Ellipses are drawn at four times their axes, so the dashed DLR ellipse is the boundary $d_{\rm DLR}= 4$. Above each panel: $P_{\rm SBW}$ of the most probable candidate, the SBW probability of the DLR host (“none” where DLR assigns no host), $f_{\rm lb}^{\rm best}$ and the smallest $d_{\rm DLR}$.
:::

Figures [%s](#fig:gallerydc2) and [%s](#fig:gallerydp2) show cutouts of the cases discussed in Sections [4.3](#sec:matrix) and [6.2](#sec:dp2res). The full set, one page per class of disagreement on each data set, is produced with the analysis.

(app:repro)=
# Appendix G. Configuration and reproducibility

:::{table} The configuration. *Choice*: a setting of the analysis. *Value*: the value used for every result in this paper. *Alternatives examined*: other values that were run at some stage, with what changed; “earlier configuration” marks alternatives last run before the present sample definition and scoring, whose numbers are therefore not quoted.
:label: tab:config

| Choice                      | Value                                                                       | Alternatives examined                                                                                                                                                                                                                                                             |
|:----------------------------|:----------------------------------------------------------------------------|:----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| SBW light model             | exponential                                                                 | de Vaucouleurs and moment Gaussian (Table [%s](#tab:profiles)); free-index Sérsic on DP2 (Fig. [%s](#fig:dp2bands)) |
| Band                        | $r$                                                                         | all bands (Figs. [%s](#fig:bands) and [%s](#fig:dp2bands))                                                                |
| Search radius               | $30^{\prime\prime}$                                                         | $15^{\prime\prime}$ on DES (earlier configuration; the DES-SN value)                                                                                                                                                                                                              |
| Point-source cut            | extendedness $\ge 0.5$ kept                                                 | no cut (Appendix [E](#app:extnone))                                                                                                                                                                 |
| Candidate quality cut       | none                                                                        | flag and signal-to-noise cut; blendedness cut (earlier configuration; Section [4.6](#sec:models))                                                                                                       |
| SBW hostless cut            | $f_{\rm lb}^{\rm best} < 0.01$                                              | swept (Fig. [%s](#fig:roc))                                                                                                                                                                                  |
| Credible-set threshold      | $P_{\rm SBW}\ge 0.05$                                                       | swept (Fig. [%s](#fig:credible))                                                                                                                                                                   |
| DLR ellipse                 | second moments                                                              | half-light ellipse (earlier configuration; DLR then nearly reproduces SBW on DP2)                                                                                                                                                                                                 |
| DLR limit                   | $d_{\rm DLR}\le 4$                                                          | swept (Fig. [%s](#fig:roc))                                                                                                                                                                                  |
| Detectability               | true peak $r < 24$                                                          | none                                                                                                                                                                                                                                                                              |
| Offset cut (simulations)    | within 3 half-light radii                                                   | within $3^{\prime\prime}$ and within $10^{\prime\prime}$ (earlier configuration)                                                                                                                                                                                                  |
| Truth match                 | released table (DC2); magnitude-aware $1^{\prime\prime}$ (OpenUniverse2024) | nearest object within $1^{\prime\prime}$ (Section [4.1](#sec:placement))                                                                                                                          |
| Reference match (real data) | nearest object within $1^{\prime\prime}$                                    | $3^{\prime\prime}$ (Appendix [A](#app:delight))                                                                                                                                                     |
| Random positions            | 10 per transient, $45^{\prime\prime}$ to $90^{\prime\prime}$                | none                                                                                                                                                                                                                                                                              |
:::

Table [%s](#tab:config) lists the choices behind the results and the alternatives that were examined.

The same choices as they are declared in the specification follow. Each card gives the options that were declared, the one the results on this page were made with, and the reasoning.

:::{astra} decisions.sbw_profile
:::

:::{astra} decisions.band
:::

:::{astra} decisions.search_radius
:::

:::{astra} decisions.dlr_max
:::

:::{astra} decisions.dlr_radius
:::

:::{astra} decisions.extendedness_cut
:::

:::{astra} decisions.sbw_hostless_cut
:::

:::{astra} decisions.candidate_quality
:::

:::{astra} decisions.p_true_threshold
:::

:::{astra} decisions.exclude_suspect
:::

:::{astra} decisions.truth_match
:::

:::{astra} decisions.dp02_sample_cuts
:::

:::{astra} decisions.transient_peak_mag
:::

:::{astra} decisions.reference_match
:::

The analysis is recorded as an ASTRA specification executed with the Lightcone command-line tool. The specification declares every input, every output with the command that makes it, and every choice of Table [%s](#tab:config) as a named decision with its alternatives; a complete set of decision values is called a universe, and the results of this paper are those of the baseline universe, with the universe that omits the point-source cut used in Appendix [E](#app:extnone). Each output file is committed together with a record of the command, the decision values, the code version and the content hashes of its inputs, and an output is remade when any of these changes. Every number in this paper is read from such an output. The simulation outputs were made at NERSC from the parquet copies of the truth and Object tables, and the DES outputs on a workstation from the public DES DR2 catalogue. The method itself is the `sbw_host` package [@sbwhost]. **\[TODO: State where the analysis repository will be made available.\]**
