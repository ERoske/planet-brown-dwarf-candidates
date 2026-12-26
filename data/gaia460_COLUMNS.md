# Guide to gaia460_vetted.csv

On 2 December 2026 ESA published a list of stars that dim a little, now and then, in the light of its Gaia satellite. Something may be crossing in front of them. We took the 460 stars on that list that were on none of NASA's lists and looked at every one in the light of NASA's TESS satellite. ESA's own paper about the list is arXiv 2612.03385 (Binnenfeld, Zucker and Mazeh). All 460 are already public there: we name no new star.

**Result:** 94 pass every planet mark (we expect about 80 of them to be real planets), 7 nearly pass, 124 fail, and for 235 we found no lap that both satellites support. The right lap was already public for 84 of the 94: for 81 on somebody's finished list, for 3 more only in ESA's own table (ESA's own lap is right for 54 in all). For the other ten the lap was on no finished list. Five of those ten have the same lap in the raw work files of GitHub user Robby955.

"Lap" is the time one trip around the star takes. An empty cell means "not measured" or "nobody said anything".

| Column | What it holds |
|---|---|
| gaia_dr4, tic | the star's number in Gaia's fourth release and in the TESS catalog |
| ra, dec | place on the sky in degrees, for mid 2017 |
| G | brightness in Gaia's light (bigger is fainter) |
| light_years | distance |
| star_temp_K, star_width_suns | the star's heat and width |
| verdict | A: passes everything and weighs under 13 Jupiters. B plus: passes, under 75 Jupiters, and too wide for a failed star of normal size. B: passes, weight unknown or its limit higher. B minus: fails one soft mark. N1: passes the light marks, but Gaia does not prove the lap. D: fails. N: no lap that both satellites support. The verdicts were fixed before we opened anybody else's table |
| planet_like | yes for A, B plus and B; nearly for B minus and N1 |
| reason | the verdict in words. A weight limit quoted here is for a round orbit |
| lap_days, lap_error_days | our lap from TESS, with its error |
| mid_dip_bjd_minus_2457000, mid_dip_error_days | the middle of one dip, in days (BJD minus 2,457,000) |
| dips_in_TESS, strength_TESS | how many dips TESS saw, and how far they stand above the noise |
| dip_permil_TESS, dip_hours | how deep (in thousandths of the light) and how long |
| dips_in_Gaia, depth_Gaia_over_TESS | dips Gaia caught at our lap, and their depth against TESS. A planet gives about 1 |
| width_jupiters | width of the crossing body in units of Jupiter's mean width. Divide by 1.023 for the unit used in most papers and in finds.csv |
| weighs_less_than_jupiters_3sigma | weight limit from Gaia's single speeds, slightly oval orbits allowed |
| single_speeds, swing_km_s, swing_error_km_s | number of speeds, and the to and fro of the star in step with the dips |
| light_centre_steady_in_dips | does the light stay in place during a dip? If it moves, another star is the one that dims |
| dimmed_star_within_arcsec, position_score_chi2 | how close to the bright star the dimmed one must be, and the score of that test |
| hidden_pairs_that_would_escape | share of made-up hidden star pairs that all our tests together would miss |
| gaia_own_lap, gaia_own_lap_right | the lap in ESA's table, and whether it is the right one |
| esa_paper_says | what ESA's paper says: candidate, thrown out (and why) or reported before |
| true_lap_on_no_finished_list | yes if we found our lap on no finished list |
| others_same_lap, others_other_lap | who else gives the same lap, and who gives another |
| earlier_claims_listed_by_daniel, daniel_says | from Netanel Daniel's table (Zenodo 25209741, CC BY 4.0). The status words are quoted as they stand there. We don't use words like "confirmed" for our own results |
| veiga_says | from Mauricio Veiga's tables (Zenodo 25390998, CC BY 4.0) |

Martín Novoa checked the same stars (Zenodo 25530884). That table is open for non-commercial use only, so we name where the laps agree and do not repeat its verdicts.
