# Biological Diphthongs, Local Foveal Charts, and Scalar Cancellation in Ants, Parasitic Butterflies, and Sperm Whales

**Interactive Inline Audio Microscope & Visual Proof (GitHub Pages):**  
**[https://atlas3dss.github.io/bio-diphthong-local-chart/](https://atlas3dss.github.io/bio-diphthong-local-chart/)**

![Six-panel empirical audit of ant pheromone diphthongs and Phengaris-Myrmica local foveal interference](docs/ant_diphthong_and_phengaris_proof.png)

## Upfront Credit & Planetary Stewardship Call to Action Across All Life

**Prior art first:** Evolutionary signaling game theory across taxa was unified by **John Maynard Smith & David Harper (*Animal Signals*, 2003)** and **Biosemiotics** (*Sebeok, Hoffmeyer, Kull*); the critique of "Universal Animal Translators" is already championed by **Earth Species Project (ESP)** and **Project CETI**; and all primary datasets audited below belong to the entomologists, chemical ecologists, and marine bioacousticians credited by name in the Dedicated PhD Lineage section. Our cross-silo local-chart bridge is offered strictly as a **contestable `S=0` working hypothesis**, not dogma.

**Call to action — preserve local living context like a seed bank:** Communication is not uniquely human. Even **Clifford Geertz**—whose canonical *"Deep Play"* (1972/1973) framed Balinese fighting cocks strictly as a human **exosomatic mirror** for constructed status hierarchy rather than autonomous avian signaling (a human-centered foveal blind spot)—documented rich interspecies detail that multispecies ethnography (**Kirksey & Helmreich 2010**; **Eduardo Kohn 2013**, *How Forests Think*) later extended directly to non-human life. **Communication may not be a universal manifold, but it is a general planetary medium across all life.** Because lost local charts cannot be reconstructed by future AI once living transmission ends (Shannon Data Processing Inequality, $I(S; Z) \le I(S; Y) = 0$), entomologists, zoologists, marine biologists, mycologists, microbiologists, botanists, anthropologists, and local/Indigenous stewards share responsibility to preserve context-paired local signaling charts—sympatric insect pairs, whale clan dialects, bird displays, microbial/fungal ecologies, and human languages—just like **DNA cryo-banks or the Svalbard Global Seed Vault**.

## Summary of Empirical Findings (`S=0` Audit across 7 Public Datasets, >29,500 Real Biological Records)

Standard algorithmic abstractions of animal signaling—most notably Marco Dorigo's (1992) scalar Ant Colony Optimization (ACO) pheromone $\tau_{ij}$ and flat total-duration summaries of whale codas—collapse **ordered two-phase transitions (diphthongs)** and **local perceptual charts** into scalar totals. Re-auditing seven open peer-reviewed biological datasets with cluster-aware permutation tests (clustered strictly by individual ant, replicate, recording, or whole recording day; seed `20261222`) demonstrates four concrete mechanisms and two clean null boundaries:

1. **96.69% Scalar Cancellation on Ant Errors (`ANT-T1`, *Czaczkes & Heinze 2015*, `n = 6,540` visits, `457` *Lasius niger* ants):**  
   On error visits, outbound pheromone (`to food`) drops by **`-0.130`** (`0.327 -> 0.197`, paired within-ant `p = 0.0002`) while inbound pheromone (`to nest`) surges by **`+0.121`** (`0.470 -> 0.591`, `p = 0.0002`). Summing outbound + inbound into a Dorigo scalar cancels **`96.69%`** of the signal (`0.797 -> 0.789`, `d = -0.007`, `p = 0.126` NULL; ant-grouped 5-fold CV `AUROC = 0.476` vs **`0.570`** for the 2D diphthong vector). The flip persists when trail pheromone is experimentally removed (`p = 0.0005`), and exhibits **lag-1 cross-visit hysteresis** (`4,344` consecutive pairs): a prior error suppresses the *next* visit's outbound confidence (`-0.106`, `p = 0.0005`) while the next inbound resets to baseline (`p = 0.731`).
2. **Spatio-Directional Dipfolds vs Scalar Value Gain (`ANT-T2`, *Czaczkes et al. 2019*, `2,838` rows; `ANT-T3`, *Wendt et al. 2020*, `1,262` rows):**  
   In `ANT-T2`, inbound recruitment concentrates disproportionately onto the shared bifurcation **stem** (`arm - stem = -0.736` inbound vs `-0.201` outbound, interaction `d = -0.294`, `p = 0.0002`; replicated in Exp2 `-0.951`, `p = 0.0002`). By contrast, food *value* (`good` vs `poor`) scales stem and arm equally (`arm - stem` `p = 0.965` NULL)—cleanly separating **scalar gain (magnitude)** from **dipfold polarity (direction/error)**. Mid-fork U-turn flips are `26.9x` asymmetric toward private memory (`18/67` vs `2/200`). In `ANT-T3`, live occupied food suppresses **inbound** deposition (`-0.459`, `p = 0.0018`, choice `34.9%`) with **outbound NULL (`p = 0.259`)**, while inanimate **glass beads** produce an exact null (`in p = 0.691`, `out p = 0.982`, polarity `p = 0.986`, choice `52.8%`; between-arm DiD `p = 0.086` on `n = 49 vs 43` ants).
3. **Network Topology & Curvature-Amplified Return Kinetics (`ANT-T4`, *Latty et al. 2017*; `ANT-T5`, *Bles, Boehly, Deneubourg & Nicolis 2018*):**  
   Argentine ants (*Linepithema humile*) do not invest high-quality food into single `Direct` trunks (`p = 0.552` NULL)—they expand **`Branched` (`9.1x`, `p = 0.003`)** and **`Connecting` cross-links (`p = 0.0036`)**. On equal-length straight vs angled paths (*L. niger*, `18` colonies), the **1st ant arrival is identical (`442 s` vs `438 s`, `p = 0.978` NULL)**, yet the **1st return trip is `2.45x` slower on the angled path (`320 s` vs `130 s`, `p = 0.0002`)**, amplifying into `13/18` straight wins (`p = 0.018`; honest anomaly: colony size `200` went `0/5`).
4. **Multimodal Foveal Blind Spots & Local Chart vs Universal (`ANT-T6`, *Sánchez-García, Wynhoff, D'Ettorre, Barbero, Casacci, Witek et al. 2025*, `5,557` rows, Zenodo `17791600`):**  
   *Myrmica scabrinodis* ants stridulate with an alternating 2-unit diphthong (`a/b`), whereas the social parasitic butterfly *Phengaris teleius* lacks ant anatomy and emits a single unit (`c`). Yet *Phengaris* collides with **6/6 Queen spectral modes** (`stdev` `387` vs `373 Hz`, `p = 0.744`, **`9.97x` closer to Queen than Worker `631 Hz`**; `thirdq/rms/enfpeak` `2.0x–3.4x` Queen-locked; `fpeak/percenfpeak` supernormal overshoot). In cross-population playback (`n = 21` paired colony replicates between natural Poland `PL` and ~30-year reintroduced Netherlands `NL`), **sympatric local parasites beat allopatric parasites `19 / 21` times (`1.97x` total `p = 0.00010`, `2.42x` antennation `p = 0.00020`, `3.00x` royal guarding `p = 0.0016`)**. On `PL` ants, foreign `tel_NL` collapses to **white noise on guarding (`0.18` vs `0.00`, `p = 0.492`)**; on `NL` ants, local `tel_NL` matches or exceeds real queens (`19.8` vs `15.2`, guard `p = 0.365`). Meanwhile pre-adoption cuticular hydrocarbons (CHC) are generic (`13.1%`, S=A `p = 0.151`, adoption `90%` S=A `p = 1.00`) and acquired post-entry (`13.1% -> 38.2%`, `d = +4.84`, `p = 0.0002`). **No universal spoof exists; generality is the local adaptation procedure, not a monolithic universal signal.**
5. **Same Scalar-Blind Turn-Handoff Diphthong in Dominica Sperm Whales (`WHALE-T1..T3`, *Sharma, Gero, Payne, Gruber, Rus, Torralba & Andreas 2024*, `12,559` real codas):**  
   - **`WHALE-T1` (Turn Handoff, `3,496` conversational pairs, `214` paired whale clusters):** Right before Speaker A hands the floor to Speaker B (`41.5%` overlap), **total scalar `Duration` is NULL (`within-whale diff = -0.0012 s`, `p = 0.891`)**, while **internal diphthong polarity shifts (`-0.0194`, `p = 0.0088`)** and **boundary end-stretch `(ICI_last - ICI_first)/(ICI_last + ICI_first)` sharpens (`-0.0365`, `d = -0.187`, `p = 0.0016`)**. *(Naive modal `+1` click ornament rate was NULL `p = 0.617`.)*
   - **`WHALE-T2` (Dyadic Coupling, `1,397` same-click turn handoffs vs within-recording shuffled null):** Cross-whale **diphthong polarity mirroring (`obs r = 0.664` vs null `0.535`, excess `+0.129`, `p = 0.00033`)** exceeds **scalar duration rubato (`obs r = 0.830` vs `0.740`, excess `+0.089`, `p = 0.00033`)**; across all `2,182` turn handoffs, `nClicks` is **anti-correlated below within-recording null (`excess = -0.144`, `p = 0.00067`)**, indicating complementary turn roles.
   - **`WHALE-T3` (Honest `S=0` Null — Clan-Level Chart Boundary):** Holding `CodaType` fixed (`1+1+3` `n = 3,418`, `5R1` `n = 1,510`) under strict **whole-day-grouped 5-fold CV** (`71–72` days, `9–10` social units inside Clan `EC1`), unit classification is indistinguishable from day-shuffled null (`p = 0.864` and `p = 0.631`). In Dominica sperm whales, the local acoustic chart resides at the **Clan** boundary (`EC1` vs `EC2`), not within-`EC1` unit micro-timing.

---

## Dedicated PhD Lineage & Primary-Literature Engagement

Like small linguistics groups preserving marginalized human speech, this empirical understanding rests on a tight-knit community of behavioral myrmecologists, chemical ecologists, and marine bioacousticians who gather primary field/lab data that simplified algorithmic models overlook:

- **Ant Pheromone Modulation, Memory Conflict & Negative Feedback:** Tomer J. Czaczkes (University of Regensburg; PhD Sheffield under Francis L. W. Ratnieks), Jürgen Heinze, Stephanie Wendt, Nico Kleinhoelting, John J. Beckwith, Anna-Lena Horsch, Florian Hartig, and Christoph Grüter. Their primary papers (*Proc. R. Soc. B* 2015, 2019; *J. R. Soc. Interface* 2020) directly discovered the outbound/inbound error inversion, private-vs-social trade-offs, and live-ant vs bead crowding controls.
- **Multimodal Social Parasitism (*Phengaris* / *Maculinea* × *Myrmica*):** Francesca Barbero, Jeremy A. Thomas, Simona Bonelli, Emilio Balletto, Karsten Schönrogge (*Science* 2009—discovered queen-distinctive stridulation and butterfly acoustic mimicry), Marco Sala, Luca Pietro Casacci, Magdalena Witek, Patrizia d'Ettorre, Daniel Sánchez-García, Irma Wynhoff, Joanna Kajzer-Bonk, István Elek Maák, Chloé Leroy (Zenodo `17791600`, 2025), David R. Nash, Thomas D. Als, and Jacobus J. Boomsma (*Science* 2008—coevolutionary CHC mosaic).
- **Ant Geometry, Repellent Nogoods & Adaptive Networks:** Francis L. W. Ratnieks, Duncan E. Jackson, Elva J. H. Robinson, Mike Holcombe (*Nature* 2004 `53–60°` bifurcation polarity; *Nature* 2005 Pharaoh's ant repellent "no-entry" pheromone), Tanya Latty, Michael J. Holmes, James C. Makinson, Madeleine Beekman (*J. Exp. Biol.* 2017), Olivier Bles, Thibault Boehly, Jean-Louis Deneubourg, Stamatios C. Nicolis (*Biol. Lett.* 2018), Audrey Dussutour (*PNAS* 2009), and Andrea Perna (*PLoS Comput. Biol.* 2012).
- **Sperm Whale Bioacoustics, Deep-Dive Physics & Combinatoriality:** Pratyusha Sharma, Shane Gero, Roger Payne, David F. Gruber, Daniela Rus, Antonio Torralba, Jacob Andreas (*Nat. Commun.* 2024); Hal Whitehead, Luke Rendell, Mauricio Cantor; and the deep-dive acoustic physics lineage of Kenneth S. Norris & George W. Harvey (1972), Bertel Møhl, Magnus Wahlberg, Peter T. Madsen, Walter M. X. Zimmer, Pernille Tønnesen, Mark Johnson, Ted Cranford, and Coen P. H. Elemans (*JASA* 2003, *Biol. Lett.* 2020, *Science* 2023).
- **Pre-2009 Foundational Ancestors:** Edward O. Wilson (1959/1962 trail-pheromone chemistry), Norris & Harvey (1972 bent-horn spermaceti reflector), Deneubourg et al. (1989/1990 double-bridge bifurcation), Philip J. DeVries (*Science* 1990—first discovered lycaenid caterpillar substrate stridulation), and Marco Dorigo (1992—abstracted Deneubourg's bridge into scalar ACO).

### Deep-Dive Bioacoustics Note: How Sperm Whales Actually Amplify Clicks at Depth

A common physics question is whether sperm whales "dive into their own clicks" to amplify them. In seawater, sound travels at `~1,500 m/s` while a sperm whale swims at `1–3.5 m/s` (`>400x` slower), so the whale cannot overtake its outgoing acoustic wave. Instead, primary bioacoustics establishes three real amplification mechanisms directly aligned with our folded-chart framework:
1. **Internal 2-Pass Folded Reflector (Bent-Horn Model; Norris & Harvey 1972; Møhl et al., *JASA* 2003; Zimmer et al. 2005):** Air snapped past the anterior phonic lips sends a pulse *backward* through the spermaceti oil case, reflects it off the concave frontal air sac, and focuses it *forward* through the junk's periodic lipid acoustic lenses—producing `~27 dB` directivity gain and up to `236 dB re 1 µPa`, the loudest biological sound on Earth.
2. **Vocal Fry Register Under Crushing Depth (*Madsen, Siebert & Elemans, Science 2023*):** Below `1,000 m`, hydrostatic pressure compresses nasal air to `< 2%` of surface volume; switching to the low-open-quotient vocal fry register (`M0`) preserves full click power using minimal pressurized air.
3. **Environmental Waveguide Amplification (SOFAR Channel & Bathymetric Echoes; *Madsen et al. 2002*; *Tønnesen et al., Biol. Lett. 2020*):** Diving into the deep sound speed minimum (SOFAR channel) traps slow-click rays away from surface/bottom loss for `>70 km` propagation without brute-force source increase.

---

## Astronomy-Style Acoustic Upcasting (`docs/audio/`)

*Myrmica* stridulation (`600–1,900 Hz`) lies inside human pitch range, but occurs as micro-Newton substrate vibrations lasting `~22 ms`. Like X-ray astronomy sonification, `scripts/upcast_bio_audio.py` generates FFT-verified 44.1 kHz parametric reconstructions directly from the measured `vibroacoustics.csv` ridge-strike rate (`n_ridges = round(fpeak * delta)`), `fpeak`, `stdev`, `thirdq`, `rms`, and `a/b` vs `c` timings—alongside a *Lasius* pheromone diphthong sonification and an actual 11-turn Dominica sperm whale dialogue (`sw085a003_20590`). Listen inline at **[https://atlas3dss.github.io/bio-diphthong-local-chart/](https://atlas3dss.github.io/bio-diphthong-local-chart/)**.

> **Transparency label:** Audio clips `00–07` are parametric spectral reconstructions from accelerometer feature tables (`vibroacoustics.csv`), not raw field microphone recordings; clip `09` reconstructs measured Dominica click timestamps/ICIs with damped multipulse clicks.

---

## Offline & End-to-End Reproduction

```bash
# 1. Verify all checksums, hygiene, JSON invariants, and FFT spectra of all 10 audio upcasts (offline):
python3 -B -W error scripts/verify_bio_diphthongs.py --strict-sums

# 2. Optional raw-data recomputation (after placing Zenodo/CETI files listed in results/source_pins.json
#    under /tmp/ant_datasets and /tmp/whale_datasets):
python3 -B scripts/run_ant_diphthong_audit.py
python3 -B scripts/run_phengaris_interference_audit.py
python3 -B scripts/run_whale_diphthong_audit.py
python3 -B scripts/upcast_bio_audio.py
python3 -B scripts/render_proof_figure.py
```

*Scope disclaimer:* `certifies_zero_unknowns = false`. All statistical claims are bounded to the seven open datasets pinned in `results/source_pins.json`.
