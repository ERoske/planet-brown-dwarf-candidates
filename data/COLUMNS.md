# What the columns mean

`finds.csv` has one row per body. `finds.json` holds the same rows, and `counts.json` the totals. `finds.csv` is the source: change a cell there, run `python code/csv_to_json.py`, and the other two follow.

An empty cell means that we do not know, or that the number would be a guess.

| Column | Meaning |
|---|---|
| name | Our label. A letter such as "b" is only our way to tell bodies apart. No official body has given it. |
| other_names | Other names of the star or the object. TIC and TOI are NASA's numbers, HD and HIP old star catalogs, Gaia DR3 and DR4 the numbers of ESA's Gaia satellite. |
| kind | planet, planet candidate with two suns, failed star, companion of a star, solar-system body, lens event, hidden star, hidden third star, odd star pair. Every one of them is a candidate. Planets here most likely weigh less than 13 Jupiters. Two of them, beside 2MASS J04133314-5231586 and 2MASS J19054346-2711254, are seen by their own light, and they probably formed the way stars do. A failed star (astronomers say brown dwarf) is too heavy to be a planet and too light to burn like a star. A lens event is a flare that happens when a dark body passes in front of a far star and its gravity bends the light. The one odd star pair is a pair of suns that something keeps dimming. |
| ra_deg, dec_deg | Place on the sky in degrees. |
| position_epoch | The date the place belongs to. J2000 unless it says something else. Stars move a little every year. |
| distance_ly, distance_low_ly, distance_high_ly | Distance in light-years, with the lower and upper end where we have them. For the very cold failed stars from Euclid we have only the two ends, and the middle stands in the main column. |
| lap_days, lap_err_days | Length of one lap (the year of the planet), in days, and its error. For the odd star pair it is the lap of its two stars. |
| t0_bjd | Middle of one dip, in Barycentric Julian Date. That is a running count of days as a clock at the center of mass of the solar system would show it. |
| dip_percent, dip_hours | How much of the star's light goes missing in a dip, and for how long. |
| width, width_low, width_high, width_unit | Width (diameter), in units of Jupiter, of Earth, or in kilometers. |
| weight, weight_low, weight_high, weight_unit, weight_word | Weight. The word says what the number is: `measured`, `at_least` (from speeds alone, because we cannot see how the path tilts), or `at_most` (the swing of the star is too small to see, so the body cannot be heavier than this). A fourth word, `from cooling models`, stands at the wide pairs, and at the two planets that we see by their own light: nobody has weighed the body. The number is read from its light, its distance and a guess about its age, because a failed star cools and fades as it gets older. It is the weakest kind. Where only a low and a high number stand, the weight can be anything between them. Where only a low number stands, the upper end is open. |
| evidence | What speaks for it: dips, speeds, timing, positions, pictures, spectrum, motion, brightness, or light bent by gravity. |
| chance_real | Our odds in percent that the thing is what we say it is. They are judgments, made after the checks. They are not the output of a formula. |
| chance_unlisted | Our odds in percent that nobody has it on a list. Filled only where we wrote such a number down. Where the body itself is somebody's maybe, the number is about the new part, such as the year. |
| list_status | One of four: `on no list we could read` (no list of planets, candidates or maybes that we could read has it; a raw table of machine signals can still hold it, or NASA's machine list can call it "not a planet", and then the row says so. A machine signal that somebody had put on a shortlist counts as a maybe); `somebody's maybe (name, date)`; `NASA maybe, weight is new`; `taken (who, date, link)`. One row, TOI-987 b, has words of its own, because NASA's list marks it a false alarm. |
| what_is_new | What we add, in a sentence or two. |
| who_measured | The telescope, the program and the team, where we know them. |
| next_dates_utc | Coming dips or passages, in Universal Time, with the error where we have one. The times are counted at the middle of the solar system, like `t0_bjd`. Seen from the Earth, a dip can come up to about 8 minutes earlier or later. |
| strongest_doubt | The best reason not to believe it. |
| skeptic | A second AI session had one job: kill the find. This is the name of that session and its verdict. `stands` means it could not. `shaken` means that a doubt remains. `nearly dead` means that it most likely is not there. `passed our own tests` means that the session which worked on the find was also the only one to check it. `not yet checked` means that nobody has tried, or that the skeptic has not finished. |
| picture | File name in `figures/`. |
| source | Where in our working notes the numbers come from. Those folders and the diary are not part of this release. |

`star_pairs.csv` lists pairs of stars that eclipse each other. `lap_from` says whether the lap comes from the eclipses or from ESA's orbit. `dip_middles_btjd` and `other_eclipse_btjd` are the middles of the two kinds of eclipse (add 2,457,000 for a Barycentric Julian Date), `dip_percent` and `other_eclipse_percent` their depths. `list_status` says who has the pair already. The other columns mean the same as in `finds.csv`.

`companion_pairs.csv` has one row for each star with a cold companion that we measured again on 1 January 2027. The place of the star is given for the year 2000, and `gaia_dr3_id` is its number in Gaia's third release (where Gaia sees two stars, the brighter one). The columns that start with `first` and `last` hold the first and the last good measurement: the date, the angle from north through east, the gap in arcseconds with its error, and the telescope. The technique is a code of the Washington Double Star Catalog: E is a wide-field survey, Ek is UKIDSS, E2 is 2MASS, Ci is an infrared picture of a single star, H is a space telescope, Hg is Gaia. `wds_style_id` is the place of the star in that catalog's style, not an entry in it. `companion_type_estimate` comes from brightness and color, not from a spectrum. `companion_type_from_public_spectrum` is filled for three companions. `companion_mag_minus_normal` says how much fainter (plus) or brighter (minus) the companion is than a normal dwarf of its type, in magnitudes, as a mean over J, H and K. The normal values are those of Trent Dupuy and Michael Liu (2012). Two equal bodies in one dot would give -0.75. `odds_pair_is_real_percent` is a judgment, like `chance_real` above, and it was made before these measurements.

`companion_measurements.csv` holds every single measurement of these pairs. `images` counts the pictures behind a value. All angles are in the frame of the year 2000. `companion_pairs.txt` and `companion_measurements.txt` hold the same numbers as plain text in fixed columns, the way journals want them, and explain their columns on top. `star_motions.csv` holds the places and motions of the stars, for `code/companion_ride.py`.

`dead.csv` lists what looked good and died: the name, what we thought, what killed it, who checked, and how it ended.

`taken.csv` lists what turned out to belong to somebody else, wholly or in part: the name, what it is, the person, the date, a link, and what is left of ours.

`gaia460_vetted.csv` holds our verdict on each of 460 stars that ESA listed in December 2026. Its columns are explained in `gaia460_COLUMNS.md`. Only the best five of them are in `finds.csv`.

`clock_notes.csv` lists four candidates of NASA's list whose dips now come a day or more away from the listed clock. They are not finds of ours and are not counted. The columns give the listed lap with its first moment, our lap, how many hours the listed clock is off on 1 January 2027 (minus means that the dips come early), and who had a better lap before us. We fitted the laps again on 2 to 4 sectors of TESS. We made no test of the place on the sky, and did not look at ExoFOP.

`clashes.md` lists the places where our own notes disagree, and which number the catalog uses.

Two words from statistics turn up in the doubts. *Sigma* measures how far a number is from what luck would give: 3 sigma is luck once in about 370 tries, 5 sigma once in about 1.7 million. *Oval* tells how stretched a path is: 0 is a circle, and close to 1 is a comet's path.
