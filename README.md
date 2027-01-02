# Candidate planets, failed stars and other faint bodies from open data

**This is a list of things in open telescope data that may be planets of other stars, failed stars and other faint bodies. Edward Roske directed the work, is responsible for the findings, and used Claude, an AI, to do much of the finding and verification. No astronomer has checked it. If you think that something here is wrong, or that it is yours, please [open an issue](../../issues) on GitHub.**

Version 2027-01-01.2. Permanent copy and citation number: [doi.org/10.5281/zenodo.25647052](https://doi.org/10.5281/zenodo.25647052) always leads to the newest version. The first version, of 25 December 2026, is [doi.org/10.5281/zenodo.25647053](https://doi.org/10.5281/zenodo.25647053).

This folder lists 420 faint bodies that seem to be out there, and 195 pairs of stars that eclipse each other. About two in five of the bodies are planets of other stars. We saw them in measurements that space agencies and observatories had already put in the open. The search ran in the last week of December 2026, on one laptop.

Every entry is a candidate. Some of them are surely wrong.

## What is in it, and how sure we are

| What | Rows | On no list we could read | On a list as a maybe | Taken by somebody else |
|---|---:|---:|---:|---:|
| Planets of other stars | 181 | 66 | 104 | 11 |
| A planet with two suns | 1 | 1 | 0 | 0 |
| Failed stars that drift alone (too heavy for a planet, too light to burn like a star) | 67 | 63 | 3 | 1 |
| Unseen companions that pull a star around, and hidden small stars | 30 | 7 | 22 | 1 |
| Wide pairs: two bodies far apart that travel together | 118 | 115 | 3 | 0 |
| Hidden third stars beside a pair that eclipses | 10 | 5 | 1 | 4 |
| Flares made by a passing star with a small companion (lens events) | 4 | 4 | 0 | 0 |
| Small worlds past Saturn, five of them beyond Neptune | 8 | 6 | 0 | 2 |
| A pair of suns that something keeps dimming | 1 | 0 | 1 | 0 |
| **All** | **420** | **267** | **134** | **19** |

The strongest ones pass three marks at once. They are on no list we could read, we give them 90% or better, and the skeptic could not kill them. That leaves 192: 21 planets, 131 failed stars, 25 bodies that are either failed stars or the lightest real stars, 10 hidden stars and 5 small worlds. None of the 21 planets is in NASA's Exoplanet Archive, neither among its planets nor among its TESS candidates (copy of 24 December 2026). David Jütte has independently posted two of them since our first version: TIC 279475245 b on 28 December and TIC 180697782 b on 30 December.

One of the maybes, TOI-987 b, is on NASA's list as a false alarm. We think that it is a planet, and say why in the catalog.

"On no list we could read" means just that. It does not mean that nobody knows. The teams that took these measurements may have seen the same thing long ago and not written it up. Some lists are closed to us (see the end of this page).

Each find goes to a second AI session with one job: kill it. This is where that stands:

| Result | Rows |
|---|---:|
| It could not kill it ("stands") | 374 |
| A real doubt is left, if only on one point ("shaken") | 39 |
| Most likely it is not there ("nearly dead") | 1 |
| It passed the tests of the session that worked on it, but no second one has tried to kill it | 6 |

The odds in the catalog (column `chance_real`) are judgment, made after the checks. They are not the output of a formula. We kept the failures, too: `data/dead.csv` has 161 things that looked good and then died or could not be shown.

## Measured again on 1 January 2027 (version 2027-01-01)

- **117 pairs of a star and a cold companion have fresh measurements.** We measured the angle and the gap between the two, mostly on archive pictures: 502 measurements from 1997 to 2024, and 459 of them come from the pictures themselves. A dot that stands still is ruled out in all 117 pairs. One that travels with the star fits in 116 of them. The one beside CD-72 1700 drifts a little, which may be its own orbit. `data/companion_pairs.csv` has one row per pair, and `data/companion_measurements.csv` has every measurement. We made these tables for a short journal note and for the Washington Double Star Catalog.
- **Four of these companions already had a public spectrum, and we had missed it.** SDSS files the one beside 2MASS J02075642+2357096 as an L dwarf (one of the warmer failed stars, or one of the lightest real stars). DESI files the other three as galaxies billions of light-years away, which is its usual mistake with L dwarfs. Ramarao Tata and colleagues described that mistake in November 2026 ([arXiv 2611.21896](https://arxiv.org/abs/2611.21896)). They worked out the types of 10,792 DESI spectra of small cold stars, and once that list is public, some of our three may turn out to be on it. We held all four against known L dwarfs, and took off the light of the bright star that leaks into such a spectrum. Three are L dwarfs. The ones beside 2MASS J02075642+2357096 and 2MASS J17520372+3055409 are L2, give or take one type. The one beside 2MASS J14314714+3744568 is L3, give or take two, where we had L8. The fourth, beside 2MASS J15042797+3508041, is too faint to tell.
- **One of them moves at the speed of its star.** It comes toward us at 70 kilometers a second, give or take 5, and its star, 2MASS J17520372+3055409, does so at 69.9, give or take 3. Of 59 very cool dwarfs, most of them type L, whose speeds Cullen Blake and colleagues published in 2010, none comes within 27 kilometers a second of that, so chance is a poor explanation. The one beside 2MASS J02075642+2357096 fits its star, too, but its speed is rougher: 12 kilometers a second away from us, give or take 8, against 14.
- **Others had measured the motion of three companions before us.** Leigh Smith and colleagues list them in a big table of 2014 ([paper](https://doi.org/10.1093/mnras/stt2156)), and we found it only now. The three stars, 2MASS J08211288+2124246, 2MASS J12333835-0024144 and 2MASS J13285435-0023576, are in the same table. Nothing there says that star and dot belong together, but the motions agree.
- **Two pairs belong to others.** Zachary Hartman and Sébastien Lépine published the dot beside 2MASS J14095125+2708078 in 2020, and the Supplement of the Washington Double Star Catalog has it. Adhir Badul had LP 490-57 with its companion on 7 December 2026, in a program behind [Badul's list](https://doi.org/10.5281/zenodo.24956918). We had missed both, and `data/taken.csv` has them now. After that we searched tables from more than 200 other catalogs and the text of 588 papers for all 117 pairs, and none of them has one.
- **Five cold dots had names before us.** Jonathan Gagné's [MOCA database](https://doi.org/10.5281/zenodo.18166118) lists the one beside 2MASS J10002692+2742062 as a T dwarf, and three more by name only. Feige Wang and colleagues looked at the one beside 2MASS J15154556+2825521 in 2017, when they hunted for quasars ([paper](https://doi.org/10.3847/1538-4357/aa689f)). None of them mentions the star. The rows say so now.
- **Nine companions are too bright for their type.** We held the brightness of every companion against normal dwarfs (Trent Dupuy and Michael Liu, 2012). These nine are 0.8 to 1.3 magnitudes too bright, so each may be two bodies in one dot, or our type is wrong. Their rows say so.
- **Small corrections.** The gaps and distances in the catalog now match the new measurements. Most of them moved by less than 1%. The largest shifts: the dot beside 2MASS J01312394+5113117 is 10.5 arcseconds from its star, and we had 9.9. And 2MASS J06165535+0254366 is 249 light-years away by Gaia's fourth release, where we had 226 from the third. Two cold dots also got the prefix that their finders use, CWISE where we had BYW: the ones beside HD 10611 and V889 Herculis.
- **The strongest list went from 194 to 192.**

## Added at 8:30 PM on 31 December 2026 (version 2026-12-31.11)

- **Three more planet candidates, all wider than Jupiter.** TESS and Gaia both see their dips, and the speeds in Gaia speak against a star as the cause. Nobody has weighed the bodies yet.
  - TIC 350174057 b, 3,100 light-years away: a lap of 2.85 days, 1.3 to 1.45 Jupiters wide, 93%. It is on no list we could read.
  - TIC 8353650 b, 1,100 light-years away: a lap of 3.18 days, 1.05 to 1.25 Jupiters wide, 92%. Its star is a small orange one.
  - TIC 121490105 b, 2,000 light-years away: a lap of 4.20 days, 1.1 to 1.3 Jupiters wide, 88%.
  - The stars of the last two stand without a lap on the raw list of Kostov and colleagues, 2025, where a program collected about 900,000 stars that might eclipse.
- **24 more pairs of stars that eclipse each other**, with laps of 0.68 to 35.87 days. We saw all of them in TESS and in Gaia.
  - 10 are on no list we could read: TIC 361178503, TIC 98291165, TIC 45605486, TIC 290817398, TIC 172735797, TIC 200404677, TIC 467383667, TIC 447085444, TIC 320026995 and TIC 401921702.
  - 11 more stand only on the raw list of Kostov and colleagues, without a lap. Three stand on other lists: one without a lap, one with a lap that doesn't fit the eclipses, and one with its lap in ESA's table of orbits.
  - TIC 334616096 needs 35.87 days for a lap on a clearly oval path. The big dip comes 9.8 days after the small one, and a small star of about 0.4 Suns makes it.
- 33 more signals that our search saw belong to others (`data/taken.csv`).
- With this the search through 2.8 million star records on a graphics card is finished for now.

## Added at 6:40 PM on 31 December 2026 (version 2026-12-31.10)

- **Four more planet candidates, all wider than Jupiter, on no list we could read.** TESS and Gaia both see their dips. None of the four reaches 90%, because nothing weighs the bodies yet.
  - TIC 446858997 b, 4,000 light-years away: a lap of 4.54 days, 1.15 to 1.35 Jupiters wide, 86%.
  - TIC 309898086 b, 2,800 light-years away: a lap of 2.87 days, 1.05 to 1.2 Jupiters wide, 84%.
  - TIC 25060793 b, 5,100 light-years away: a lap of 4.75 days, 1.6 to 1.9 Jupiters wide, 57%.
  - TIC 163653516 b, 3,800 light-years away: a lap of 3.61 days, 1.25 to 1.55 Jupiters wide, 51%.
- **35 more pairs of stars that eclipse each other**, with laps of 0.74 to 17.01 days. We saw all of them in TESS and in Gaia.
  - 14 are on no list we could read: TIC 322956545, TIC 73085719, TIC 18879781, TIC 201736873, TIC 201419352, TIC 239628394, TIC 447092702, TIC 189271441, TIC 422091560, TIC 117539285, TIC 53820655, TIC 37642943, TIC 164052668 and TIC 431582170.
  - 13 more stand only on the raw list of Kostov and colleagues, without a lap.
  - Five are marked as possible pairs in the table of IJspeert and colleagues (2024), also without a lap. Three more stand on other lists with a lap that doesn't fit the eclipses.
- **Two pairs of ours were posted by somebody else a few hours after us.** Snowstar38 put TIC 134636241 and TIC 266735957 on GitHub at 19:48 UTC. Ours had been public since 16:16 UTC. Their rows now name both.
- 37 more signals that our search saw belong to others (`data/taken.csv`), and one was a false alarm (`data/dead.csv`).

## Added at 6 PM on 31 December 2026 (version 2026-12-31.9)

- **A planet candidate with a year of one day, on no list we could read.** TIC 942263 b circles a star 4,700 light-years away in 24 hours and 36 minutes. It is 1.6 to 1.9 Jupiters wide, and our odds that it is a planet are 94%.
  - TESS saw 150 of its dips in eight stretches between 2019 and 2026, and Gaia saw it on six visits. In both telescopes the star loses 1.6% of its light.
  - The star doesn't swell in step with the lap, as it would beside a failed star or a small star.
  - The strongest doubt: in Gaia the dip is deeper in red light than in blue, which could mean a faint red pair of stars hidden in the light (5%).
  - Nobody has weighed it yet. The star is of magnitude 14.6, high in the sky of the south in January, and it dims every day.

## Added at 4:40 PM on 31 December 2026 (version 2026-12-31.8)

- **Five more planet candidates, all wider than Jupiter, on no list we could read.** TESS and Gaia both see their dips, with nearly the same depth. None of the five reaches 90%, because nothing weighs the bodies yet.
  - TIC 47542915 b, 7,700 light-years away: a lap of 2.23 days, 1.55 to 1.8 Jupiters wide, 84%.
  - TIC 162805682 b, 4,400 light-years away: a lap of 3.50 days, 1.2 to 1.35 Jupiters wide, 84%.
  - TIC 162679557 b, 6,500 light-years away: a lap of 4.50 days, 1.85 to 2.0 Jupiters wide, 72%.
  - TIC 173176389 b, 2,700 light-years away: a lap of 4.16 days, 1.3 to 1.45 Jupiters wide, 64%.
  - TIC 364102781 b, 7,500 light-years away: a lap of 5.34 days, 1.4 to 1.8 Jupiters wide, 53%.
- **Six more pairs of stars that eclipse each other.** TIC 317176454 (6.33 days) and TIC 399589960 (1.70 days) are on no list we could read. TIC 24916059, TIC 44644283, TIC 342429928 and TIC 160645435 stand only on the raw list of Kostov and colleagues, without a lap.
- **We asked ESA's Gaia DR4 itself about every star of ours**, in its table of eclipsing stars and in its table of orbits.
  - One pair goes to its owner: the table of eclipsing stars has TIC 118577507 with our lap. That corrects what we wrote about it in version 2026-12-31.7.
  - The lap of TIC 10020334 (9.09 days) stands in the table of orbits. The dates and the depth of its eclipses are on no list we could read.
  - Seven stars that have a failed star beside them on our list look like close pairs themselves. Each would be a system of three bodies, and their rows now say so.
- **One more doubt.** The list of false alarms of the KELT survey (2018) names the star of TIC 55655482 b with a large swing in speed. We think two rows were mixed up there, and the row now says why.
- 24 more signals that our search saw belong to others (`data/taken.csv`), and nine were false alarms (`data/dead.csv`).

## Added at 3 PM on 31 December 2026 (version 2026-12-31.7)

- **Three more planet candidates about as wide as Jupiter, on no list we could read.** All three were seen in the light of two telescopes, TESS and Gaia, with dips of the same depth.
  - TIC 160857015 b, 3,500 light-years away: a lap of 3.04 days, 1.15 to 1.4 Jupiters wide, 93%. Its star keeps still in Gaia, so the body is lighter than about 45 Jupiters.
  - TIC 120061953 b, 3,300 light-years away: a lap of 3.67 days, 1.0 to 1.4 Jupiters wide, 85%.
  - TIC 135173097 b, 4,300 light-years away: a lap of 2.58 days, 1.2 to 1.5 Jupiters wide, 79%.
  - Their stars are faint. Nobody has weighed the three bodies, and there are no sharp pictures or spectra yet.
- **14 more pairs of stars that eclipse each other**, with laps of 0.46 to 11.64 days. Six of them are on no list we could read: TIC 161271000, TIC 379470105, TIC 287359019, TIC 413274904, TIC 22030751 and TIC 194356946. Five more stand only on the raw list of Kostov and colleagues, without a lap. ESA's Gaia DR4 already labels the last three as eclipsing, so only the lap is ours there.
- **One pair of ours goes to its owners.** The table of IJspeert and colleagues (2024) has a lap for TIC 113458132, which we had missed. We then compared every star of ours that has a TIC number with that table.
- Nine more signals that our search saw belong to others (`data/taken.csv`), and 16 were false alarms (`data/dead.csv`).

## Added later in the afternoon of 31 December 2026 (version 2026-12-31.6)

- **38 of our star pairs belong to other people, and the table now names them.** We had looked for owners by searching GitHub for each star number, and that search doesn't show big tables. So we had missed two large public collections. One is [Eclipses by Appointment](https://github.com/Snowstar38/eclipses-by-appointment) by the GitHub user Snowstar38, with 10,855 eclipsing systems. The other is [Skydex](https://skydex.org), an open ledger with more than 4,000 posts, where minimumnz had nine of our pairs on 11 December. Mikhail Mukhanov ([Zenodo 24876885](https://doi.org/10.5281/zenodo.24876885)) had six of them on 5 December. All of them were public before our table was. Two more pairs are now marked as somebody's maybe.
- **Three pairs were in our version of 25 December before any list that we could read named them as eclipsing:** TIC 334835218, TIC 339672790 and TIC 446683150. Snowstar38's catalog has had the first two since 26 December, with the same laps, and notes one eclipse of the third.
- **Planets and failed stars.** We compared every one of our bodies with both collections, by number and by place in the sky. No body on our strongest list has a new owner.
- **A planet candidate about 1.5 Jupiters wide with a lap of 3.08 days**, TIC 344987101 b, 4,700 light-years away. TESS saw 55 of its dips and Gaia passed by during six, and both see the same depth. A small star of the same width isn't excluded, so the odds are 75%.
- **One more pair of stars that eclipse each other**, TIC 303532845 (3.17 days): a star of about 0.24 Suns circles a brighter one.
- Three more signals that our search saw belong to others (`data/taken.csv`), and four were false alarms (`data/dead.csv`).

## Added in the afternoon of 31 December 2026 (version 2026-12-31.5)

- **A planet candidate about 1.8 Jupiters wide with a lap of 1.54 days**, TIC 231970697 b, 4,700 light-years away. TESS saw 82 of its dips and Gaia passed by during eight, and both see the same depth. The star's speed swings by less than 14 km/s, where a small star would make 25. A skeptic gives it 90%. Nobody has weighed it.
- **A second one with a lap of 4.02 days**, TIC 290464156 b. Here a small star of the same width isn't excluded, so the odds are 63%.
- **Two more pairs of stars that eclipse each other**, TIC 201791459 (0.57 days, probably with a third star) and TIC 119444468 (5.99 days).
- **Owners.** We compared our finds with three more sources: the table of Salinas and colleagues (2026), the vetted candidates of RAVEN (Lafarga and colleagues, [Zenodo 19661443](https://doi.org/10.5281/zenodo.19661443)), and about 975 public result tables of a Gaia DR4 group ([GitHub](https://github.com/phillippro/Gaia-DR4)). No find on our strongest list was in them. Salinas and colleagues have one dip each of TIC 139470998 b and TOI-7743.01, and our tables now say so. Four more signals that our search saw belong to others: `data/taken.csv` has them.
- **The strongest list went from 189 to 190.**

## Added at noon on 31 December 2026 (version 2026-12-31.4)

- **Six more failed stars and very light stars beside a brighter star**, 218 to 460 light-years away. They end the search that began in version 2026-12-31.3: it went through 78,109 stars. A skeptic measured all six again with its own program, and all six stood. Four of them have odds of 90% or better.
- **Two more pairs of stars that eclipse each other.** TIC 256242853 has a lap of 14.93 days on an oval orbit. TIC 280684944 has a lap of 1.77 days, and its smaller star is about a fifth as wide as the Sun.
- **Three more dots belong to others**: a pair and a single failed star on the list of the Backyard Worlds volunteers (Schneider and colleagues, 2026), and a failed star known since 2010. `data/taken.csv` has them.
- **The strongest list went from 185 to 189.**

## Added at noon on 31 December 2026 (version 2026-12-31.3)

- **11 more failed stars and very light stars beside a brighter star**, 260 to 462 light-years away. They come from the same UKIRT pictures as the 60 below, but their stars drift more slowly over the sky, so luck is the bigger worry. A skeptic measured every one of them again with its own program, and all eleven stood. Seven of them have odds of 90% or better. Two more dots turned out to be known failed stars (UltracoolSheet), so they went to `data/taken.csv`.
- **One more candidate planet the size of Jupiter**, TIC 318214278 b: 1.2 Jupiters wide, a lap of 2.7706 days, seen by Gaia and TESS, odds of 57%.
- **Owners we had missed.** We read three more lists. Evangelos Polymeras ([list](https://github.com/bapoliss/exoplanet-candidates)) posted the lap of TIC 136888285 b about five hours before us. Peter Knowles ([list](https://doi.org/10.5281/zenodo.25672450)) had two of our Jupiter-size candidates, TIC 297901513 b and TIC 75940449 b, on 26 December, and the dips of the star pair TIC 37077383 as a planet candidate. Jason Peyton's [Ogiebo Survey](https://github.com/ogienet/ogiebo-survey) has the dips of TIC 24090206 and TIC 177505785. The tables give them the credit. None of our star pairs is among the 100,000 of the [EMONT catalog](https://doi.org/10.5281/zenodo.24886983).
- **The strongest list went from 178 to 185.**

## Added later on 31 December 2026 (version 2026-12-31.2)

- **60 failed stars and very light stars that travel with a brighter star**, 217 to 326 light-years away. We found them in the pictures of the UKIRT and VISTA telescopes. Two skeptics measured every one of them again with their own programs, and 58 of the 60 stood. Two are shaken. One of the 58 is on the list of dots that Richard Atkinson left out of their own catalog. We knew of no spectrum of them then. Four turned out to have a public one, and a team had looked at a fifth with the Magellan telescope in 2017 (see version 2027-01-01). At the bottom of the weight range they are failed stars, at the top the lightest real stars.
- **16 candidate planets the size of Jupiter, seen by two telescopes.** We searched 2.8 million star records of ESA's Gaia DR4 for repeating dips, on the graphics card of the same laptop, and looked for the same dips in NASA's TESS pictures. A skeptic then sorted out the pairs of stars. The 16 that are left have laps of 1.2 to 5.4 days and odds of 55 to 88%. Nobody has weighed them, and a small star of the same width would look alike. Their stars are rich in metals, as the stars of big planets tend to be, and those of the pairs aren't. The skeptic thought of that test late, so we left it out of the odds. Two of them stand on a list of eclipsing pairs (V. Kostov and colleagues, 2025). Two others had been posted by Peter Knowles five days earlier, and one is on the list of Jason Peyton (see version 2026-12-31.3).
- **Seven more came out of the same search and belong to others**, who posted them before us: Didh, Kirils, Jason Peyton, Justin Jinsik Kim. `data/taken.csv` has the links.
- **37 more pairs of stars that eclipse each other**, from the same search. Most of them stand on the raw list of about 900,000 unvetted stars by Kostov and colleagues, but without a lap. We give the lap, the depth of both dips, and what kind of star the second one is.
- **11 planets that were on somebody's list and now have a lap or a ceiling for the weight.** TIC 318013179.01 (163.63 days, 1.8 times as heavy as Jupiter) and TIC 455238504.01 (33.876 days, 1.5 times) were known to the WINE team by a single dip. TIC 251057075 b (25.989 days) and TIC 136888285 b (27.778 days) got their lap from new TESS pictures. Evangelos Polymeras had posted the lap of the second one about five hours before us. TOI-2832.01, TOI-7743.01, HATS699-050 b, TIC 92304420.01, TIC 235039711.01, TIC 186072225.01 and TIC 143842198.03 got a ceiling.
- **Four planets that cross rarely**, all at stars where volunteers or others had seen the first dips: a second body at TIC 139470998 (new), a clock for the first one, the second dip of TIC 398734374, and a lap that shrinks at TIC 60479865.
- **Four worlds beyond Neptune:** F16, F13, F12 and F09, about 90 to 230 kilometers wide, seen over 2 to 9 years. All four showed up again in pictures that the search had not used.
- **A failed star that drifts alone** next to the bright star 6 Sextantis on the sky: CWISE J095116.50-041335.1, type T2 to T4.
- **Two bodies at the planet line in young groups:** a dot of about 10 Jupiters that moves with a red dwarf 269 light-years away (Gaia DR3 5844883348015456640, 88%), and 2MASS J12001178-7812326, a member of the group around epsilon Chamaeleontis with about 12.
- **Gone:** the last lead that we could not decide, TIC 158458147, is a pair of stars. The other nine are in the table now. 30 stars of the Gaia search went to `data/dead.csv`, most of them because TESS does not see the dips. Two of the 30 stay open, because TESS is nearly blind there.
- **The strongest list went from 125 to 178.** Partners that may weigh 80 Jupiters or more now have a line of their own there, because they may be real stars.

## What changed on 31 December 2026

- **The open checks are done.** 30 rows of the first version had no second check, and many others had a doubt left. More than 20 sessions worked on them for one night. The strongest list went from 106 to 125.
- **New: 74 pairs of stars that eclipse each other**, in `data/star_pairs.csv`. For 43 of them we could read no list that has the eclipses. For 14 more the lap stands in ESA's orbit table and the eclipses are new, and 7 were listed as possible pairs without a lap. The rest belong to others, who are named there (38 more had to go to others that afternoon, see above). Most of these pairs eclipse only once in two months or more. 12 of them show both kinds of eclipse. We also looked for a planet's dip in the light of 76 such stars and found none.
- **New: a planet seen by its gravity**, in light that the OGLE team recorded in May 2004 (OGLE3-ULENS-2828). We give it 85%.
- **Gone:** small worlds 10 and 1084, HD 84862 b and the red dwarf of HD 15524 turned out to be on somebody's list. The two waves of HD 156985 are dead: the star's own spin makes the bigger one.
- **Corrected:** TIC 219489513, the planet with two suns, has twelve possible years. We had said six. A dip on the nights of early January is unlikely (1 to 4%), and a missing one says nothing.

## Ten to look at before the others

| Name | Light-years | What it seems to be | Our odds | Who had it |
|---|---:|---|---:|---|
| **2MASS J0413-5231**, a faint red dot beside the star | 168.3 | about 11 Jupiters, if the star is as young as it seems (about 45 million years). We see its own light. It has kept pace with a small red star since 2010, about 440 Earth-Sun distances away from it | 93% | on no list we could read |
| **2MASS J1905-2711**, a very red dot beside the star | 224 | about 11.5 Jupiters, if the star is as young as its group (about 24 million years). We see its own light, too. It has kept pace with a small red star since 2012, about 950 Earth-Sun distances away from it | 90% | on no list we could read |
| **CD-72 1700**, a cold dot beside the star | 54 | a failed star, type T0.5 to T3. It has kept pace with a close pair of red dwarfs since 2000, about 445 Earth-Sun distances away from it. The age of the pair is open: 31 to 74 Jupiters at 1 to 10 billion years, 12 to 18 at 200 million | 98% | on no list we could read |
| **TIC 100504488**, two planets | 596 | 0.685 Jupiters every 61.9 days, and 25 Earths every 25.9 days. Dips, speeds and timing agree | 98% each | somebody's maybe: three dips, no year; the years and weights are new |
| **CWISE J0232-3616** | 165 | a failed star, type T2. Two space telescopes split its light and see water and methane | 99% | on no list we could read |
| **L 273-106 b** | 33.4 | at least 6.1 Earths every 4.13 days, around a small red star | 96% | on no list we could read |
| **TIC 279475245 b** | 1,171 | about 2 Jupiters every 508 days, on a path as stretched as a comet's | 97% | on no list when we published it. David Jütte has posted it since, with the same year |
| **TIC 219489513** | 1,480 | 0.79 Jupiters wide, around two suns at once. Its year is still open, because twelve lengths between 58 and 381 days fit. The path swings, so it may not cross either star again for years | 90% | on no list we could read |
| **TIC 28678514**, a third star | 2,050 | about 1.24 Suns, once around in 169 days. It makes the eclipses of a pair come early and late. Two public lists had tested the pair for it and left it out | 99% | on no list we could read |
| **TIC 334835218**, a pair of stars | 431 | two red dwarfs, 10 to 16 million years old, that eclipse each other every 86.26 days. Next eclipse: 9 March 2027, 10:22 UTC | 99% | on no list when we published it on 25 December 2026. The GitHub user Snowstar38 has listed it since, with the same lap |

"Every 62 days" is one trip around the star, the planet's year. Weights that say "at least" come from star speeds alone. Those can't tell how the path is tilted.

## What the files are

| File | What it holds |
|---|---|
| `data/finds.csv`, `data/finds.json` | the catalog, one row per body, the same rows in both |
| `data/star_pairs.csv` | 195 pairs of stars that eclipse each other, and who had which one first |
| `data/companion_pairs.csv`, `.txt` | 117 stars with a cold companion, measured again on 1 January 2027: one row per pair. The `.txt` file holds the same as plain text, with its own guide on top |
| `data/companion_measurements.csv`, `.txt` | all 502 measurements of these pairs, with date, angle, gap, error, telescope and method |
| `data/COLUMNS.md` | what every column means |
| `data/counts.json` | the totals by kind, list and verdict, made from the catalog |
| `data/dead.csv` | what looked good and died, what killed it, and who checked |
| `data/clock_notes.csv` | four candidates of NASA's list whose listed lap has run off by a day or more. Not finds of ours, and not counted |
| `data/taken.csv` | what turned out to belong to somebody else, wholly or in part: 603 entries with name, date and link |
| `data/gaia460_vetted.csv` | our verdict on 460 stars that ESA listed in December 2026: 94 pass every planet test |
| `data/gaia460_COLUMNS.md` | the guide to that file |
| `data/clashes.md` | where our own notes disagree, and which number we used |
| `figures/` | pictures of the finds that survived. Where a picture and the catalog differ a little, the catalog is newer |
| `code/` | the search programs and the checkers, cleaned up for reading |
| `METHOD.md` | each search in one paragraph, with its pass marks and its practice results |
| `DATA_CREDITS.md` | the archives and missions we used |

## Check one yourself

Take TIC 55655482. We say that something as wide as 1.205 Jupiters crosses it every 3.96 days, hides about 1% of its light for 2.7 hours, and weighs about 67 Earths. The dips are not ours. NASA's ExoMiner++ team named the star as a planet candidate in February 2025 ([arXiv 2502.09790](https://arxiv.org/abs/2502.09790)), and the ExoFOP user kzhu posted it in March 2025. The weight is ours.

1. Get Python with `numpy`, `astropy`, `scipy` and `matplotlib`.
2. Run `python code/tess_light.py 55655482 --lap 3.9598597 --t0 2458843.82618 --hours 2.66`. It fetches the star's light from NASA's open archive, lays all dips on top of each other and prints how deep they are. We got 15 dips. The odd and the even ones are equally deep, and nothing happens half a lap later. Two stars that eclipse each other would usually fail one of these tests.
3. Try a wrong lap: `--lap 3.7`. Nearly all of the dip goes away.
4. Look at the pixels. Is it this star that dims, or a neighbor? Run `python code/where_is_the_dip.py 55655482 101.31457 61.49233 --lap 3.9598597 --t0 2458843.82618 --hours 2.66 --sectors 20,60`.
5. Look at the star's own page on [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=55655482), where teams write down what they know.

Two lists call this star a double. One of 2018 seems to have mixed it up with another star ([Collins and colleagues](https://arxiv.org/abs/1803.01869)). One of 2022 has two stars that eclipse each other every 7.92 days, twice our lap ([Prša and colleagues](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/258/16)). The skeptic tested both ideas and found no second star. The light alone can't settle this, because two equal stars would also give equal dips. The speeds do: nine nights with the NEID instrument swing with 3.96 days and not with 7.92.

The next dips should come at these times (UTC): 2026-12-27 09:22, 2026-12-31 08:24, 2027-01-04 07:26, 2027-01-08 06:29. If they don't, we are wrong.

For a planet known by speeds alone, get the star's public speeds from the DACE archive in Geneva and run `code/speed_search.py`.

## Who did what

Edward Roske (ORCID [0009-0002-2502-356X](https://orcid.org/0009-0002-2502-356X)) directed the work and is responsible for the findings.

Claude, an AI made by Anthropic (the model was Claude Opus 5.6, running in Claude Code), did much of the finding and verification, and wrote the programs and these pages. Many copies of it worked side by side. Some searched. Others only tried to break what the searchers had. That is not the same as a review by people, because all the copies share the same habits and the same blind spots.

The telescope teams took the measurements. The column `who_measured` names the telescope, the program and the team, where we know them.

## Who was there before us

Many of these bodies were on somebody's list before we looked. `data/taken.csv` has the full account. If we missed your name, please tell us, and we will add it.

- **Nora Eisner and the volunteers of Planet Hunters TESS** saw many of the rare dips years ago ([arXiv 2011.13944](https://arxiv.org/abs/2011.13944)). They also have a second dip clock for TOI-5182.
- **Rafael Brahm's team** and **the NGTS team** posted several of our giants as maybes on [ExoFOP](https://exofop.ipac.caltech.edu/tess/view_ctoi.php) in 2020 and 2021. The NGTS team had also watched TIC 125731343 since 2018, as its candidate NOI-102329. So did the ExoFOP users mason, slee, vincent, salinas, steuer, kzhu, lafargamagro, spencer and montalto, and dragomir and essack for the TSTPC working group. **Diana Dragomir** had three of our stars on a TESS observing list for single dips in July 2020 ([list](https://tess.mit.edu/public/DDTs/ctls/DDT024_CTL_08.02.csv)).
- **Faith Hawthorn and colleagues** listed stars with two dips years apart ([arXiv 2310.17268](https://arxiv.org/abs/2310.17268)). TIC 140750416 b and TIC 176518126 b are two of them. We only added their years, from the newest pictures. Hawthorn's [thesis](https://warwick.ac.uk/fac/sci/physics/research/astro/theses/faithhawthorn.phd.pdf) has the year of TIC 224279805 b.
- **Thomas Crockett** has a large list of dips ([eumemic/exoplanets](https://github.com/eumemic/exoplanets)). Three of our planets were on it, and so were the inner clock of TOI-2892 and the year of TIC 224279805 b.
- **David Jütte** ([Zenodo 25631878](https://doi.org/10.5281/zenodo.25631878)) and **Andrew Roberts** ([Zenodo 25146448](https://doi.org/10.5281/zenodo.25146448)) worked out possible years for two of our giants. David Jütte also put TIC 36541001 b on Zenodo on 25 December 2026, with two dips and 21 possible years. The code in the same record has the right lap of TIC 4598935 b (TOI-6469), where NASA's list has a wrong one, and says that the follow-up teams know it already. **J. Dong and colleagues** had that star on their list of warm giants in 2021 ([J/ApJS/255/6](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/255/6)). Andrew Roberts had the second dip of TIC 36541001 b on 13 December, together with three dips of TIC 149965576 b. Roberts also has a long list of possible triple stars ([Zenodo 25600783](https://doi.org/10.5281/zenodo.25600783)). One of our third stars was tested for it and left out.
- **Derek Gathright**, also working with Claude, had one of our lens events on [skydex.org](https://skydex.org/kmtnet-short-lenses-crossing-giants) a day before us.
- **Austin Claybrook** posted the inner planet of HIP 3279 ([Zenodo 25143369](https://doi.org/10.5281/zenodo.25143369)). The same author had the dips of TIC 449364639 b and took them off the list, because the speed of the star changes a lot ([Zenodo 25560509](https://doi.org/10.5281/zenodo.25560509)).
- **Apurv Anand** ([tess-period-rescue](https://github.com/apurvanand943/tess-period-rescue)), **Serigne Saliou Lo** ([Zenodo 25450517](https://doi.org/10.5281/zenodo.25450517)), **Jon McBee** ([duo-transits](https://github.com/coracle-us/duo-transits)) and **Pagés Navarrete** ([arXiv 2611.03019](https://arxiv.org/abs/2611.03019)) worked out the years of planets seen only once or twice, many of them the same as ours. Apurv Anand's list also has the right years of TIC 36541001 b and TIC 149965576 b, among 37 and 16 possible ones. **Gilles Dubuc** ([Zenodo 24436259](https://doi.org/10.5281/zenodo.24436259)) has the years of four of our giants, too. For TIC 176518126 b, Dubuc's machine gave our year 59% on 22 November 2026, before the new dips could settle it.
- The GitHub user **wrong-nebula** ([claudestronomy-pilots](https://github.com/wrong-nebula/claudestronomy-pilots)) posted a year for TOI-4317.01. It is one of the 16 that we leave open.
- **NASA's team** labels signals by machine in the list ExoMiner++ ([Zenodo 17707413](https://doi.org/10.5281/zenodo.17707413)). It calls three of ours planet candidates. For two of them no person had said so.
- **Salinas and colleagues** teach a machine to find planets by their dips ([arXiv 2502.07542](https://arxiv.org/abs/2502.07542), [arXiv 2610.24882](https://arxiv.org/abs/2610.24882)). They had TIC 306349135 b in October 2026, and in 2025 the dips of TIC 275267824 b and TIC 99919551 b, with longer years, and one dip each of TIC 36541001 b and TIC 149965576 b.
- **Bayesian Exoplanets** ([site](https://bayesianexoplanets.github.io), [method](https://arxiv.org/abs/2601.07465)) is a search by Robnik, Seljak and colleagues. Its table of new candidates has our second clock of TOI-2215 since 24 September 2026, and a note of 19 November says that the dips of TOI-3958.01 and TOI-2892.01 come early or late.
- The GitHub user **theosteige** ([astra-exoplanets](https://github.com/theosteige/astra-exoplanets)) had the same clock of TOI-2215 on 13 December 2026, and the clock of HD 144628 b as a signal to test. The GitHub user **Ennui92** ([planet-hunt-site](https://github.com/Ennui92/planet-hunt-site)) published the one of TOI-2215 as a planet candidate on 19 December ([Zenodo 25400479](https://doi.org/10.5281/zenodo.25400479)). **Paul Barbaste** posted another clock for TOI-2215 ([skydex.org](https://skydex.org/tess-three-planet-candidates)). Bayesian Exoplanets has that one, too.
- **Kyle Pearson** (Exoplanet Science Lab, [data](https://github.com/pearsonkyle/Exoplanet-Science-Lab-data)) timed the dips of thousands of planets by machine. The table of 8 December 2026 flags the unsteady dips of five of our stars.
- The GitHub user **colindm** ([exofinder](https://github.com/colindm/exofinder)) had our third clock of TOI-6704 on 30 November 2026. **David H. Brown** ([Zenodo 23285522](https://doi.org/10.5281/zenodo.23285522)) had seen it on 9 October and set it aside as too weak.
- **A. Binnenfeld, S. Zucker and T. Mazeh** published ESA's list of crossings ([arXiv 2612.03385](https://arxiv.org/abs/2612.03385)). **Ricardo Pinho** ([Zenodo 24945203](https://doi.org/10.5281/zenodo.24945203)), **Netanel Daniel** ([Zenodo 25209741](https://doi.org/10.5281/zenodo.25209741)), **Sean Russell** ([Zenodo 25082063](https://doi.org/10.5281/zenodo.25082063)), **Martín Novoa** ([Zenodo 25530884](https://doi.org/10.5281/zenodo.25530884)), **Mauricio Veiga** ([Zenodo 25390998](https://doi.org/10.5281/zenodo.25390998)), **Rick Barber** ([Zenodo 25112916](https://doi.org/10.5281/zenodo.25112916)), **Shikhar Sehgal** ([Zenodo 24881625](https://doi.org/10.5281/zenodo.24881625)) and the GitHub user **Robby955** ([gaia-tess-vetting](https://github.com/Robby955/gaia-tess-vetting)) checked it before us.
- **William Thompson and colleagues** fitted Gaia's star positions by machine ([arXiv 2611.12841](https://arxiv.org/abs/2611.12841), exopo.st). Their table has nearly every companion that we saw in star positions.
- The GitHub user **kylearcher** ([arcmageddon](https://github.com/kylearcher/arcmageddon)) fitted Gaia's raw positions of near red dwarfs. Three of our candidates are in that list of 7 December 2026, and **Destriez and colleagues** ([arXiv 2610.31006](https://arxiv.org/abs/2610.31006)) had one of the three before.
- **C. Moutou and colleagues** ([arXiv 1311.5271](https://arxiv.org/abs/1311.5271)) saw the slow pull on HIP 91258 in 2014, and **Do O and colleagues** ([arXiv 2609.37160](https://arxiv.org/abs/2609.37160)) weighed it.
- **Diogo Semedo** ([Zenodo 25574109](https://doi.org/10.5281/zenodo.25574109)) tested 3,247 big TESS candidates with Gaia's raw speeds. For nine planets that we weighed as well, this table has an upper limit, looser than ours. The project **gaia-orbit-transits** ([GitHub](https://github.com/munimtechnologies/gaia-orbit-transits)) did such tests, too, and found no clear answer for the planets in our catalog.
- **Dominic Oddo** ([gaia-tess-eb-atlas](https://github.com/doddo15/gaia-tess-eb-atlas)) had three of our ten third stars, with their laps, in a table of 18 December 2026. The project **Transit Trials** ([derek/transit-trials](https://github.com/derek/transit-trials)) had one of these three on 29 November 2026 (it also noted the lap of TIC 205067995 on 6 December), and **ESA's Gaia team** has its path. **Amaury Triaud and colleagues** ([arXiv 1707.07521](https://arxiv.org/abs/1707.07521)) and **Andrei Tokovinin** (Multiple Star Catalog) knew another. **Veselin Kostov** had put another of these pairs, TIC 350479496, on a TESS observing list of June 2020 because its eclipses do not keep time ([list](https://tess.mit.edu/public/DDTs/ctls/DDT020_CTL_08.01.csv)). TIC 53901695, the pair that something keeps dimming, is on the same list as a triple. In 2025 Kostov and colleagues marked the clock of one more as possibly unsteady.
- **Fabian Juenemann** ([catalog of stars that dim](https://doi.org/10.5281/zenodo.25637048)) had the third star of TIC 373904016 on 23 December 2026, from the same two signs that we used: eclipses that come early or late, and an orbit in ESA's table with the same beat. That catalog also names what other people had reported about each of its stars.
- The GitHub user **phillippro** ([Gaia-DR4](https://github.com/phillippro/Gaia-DR4/tree/HEAD/brown-dwarfs/moons)) had the faint star 2MASS J07492391-3548271 B in a list of 132 very cool dwarfs, and had looked for moons around it, a few hours before we noticed it.
- **Lammers and Winn** ([arXiv 2612.37695](https://arxiv.org/abs/2612.37695), 22 December 2026) looked for partners of pulsating stars in the same way that we did, on 52 stars that ESA lists with an orbit. None of our three is among them.
- **Marc Faschian** ([arXiv 2612.26493](https://arxiv.org/abs/2612.26493)) had the planet of TIC 20821913.
- **Zesen Huang and the OpenRSI Astronomy team** ([list](https://huggingface.co/datasets/huangzs/decam-tno-candidates)) had our small worlds 10 and 1084 in late November and early December 2026. **F. M. Giorgi** ([Zenodo 25157200](https://zenodo.org/records/25157200)) and **Josh Ludan** ([skydex.org](https://skydex.org/decam-tno-t5b210)) had number 10, too.
- **Kareem El-Badry and colleagues** (OpenOrbit, [arXiv 2612.30798](https://arxiv.org/abs/2612.30798)) and **Fabo Feng** had HD 84862 b. The volunteers of **Planet Hunters TESS** saw both dips of HD 15524 in early 2023 and named a small star as the likely cause ([talk](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2750165)).
- **Kapsoulis** ([Zenodo 25305275](https://zenodo.org/records/25305275)), **Dmitriev** ([Zenodo 25327349](https://zenodo.org/records/25327349)) and others had nine of our star pairs. **Snowstar38** ([Eclipses by Appointment](https://github.com/Snowstar38/eclipses-by-appointment)), **minimumnz** ([skydex.org](https://skydex.org/gaia-dr4-astrometric-eclipses)), **Mikhail Mukhanov** ([Zenodo 24876885](https://doi.org/10.5281/zenodo.24876885)), **Théo Chopard-Vilhem** ([Zenodo 23986126](https://doi.org/10.5281/zenodo.23986126)), **Tekulapally** ([Zenodo 25226268](https://doi.org/10.5281/zenodo.25226268)), **Jack Wallner** ([skydex.org](https://skydex.org/gaia-dr3-long-period-orbit-eclipses)), **J. West-Roberts** and **Mitch Coolican** ([skydex.org](https://skydex.org/gaia-dr4-eight-eccentric-eclipsers)) had 38 more. The column `list_status` of `data/star_pairs.csv` names them. The project T16 has TIC 339672790 in a table ([Zenodo 25770306](https://zenodo.org/records/25770306)). **L. IJspeert and colleagues** (2024) had listed seven as possible pairs.
- The Hugging Face user **phanerozoic** ([orbitlight](https://huggingface.co/datasets/phanerozoic/orbitlight)) weighed TOI-347 b, TOI-853 b and TOI-3185 b in October 2026, before us. **Tian, Zhu, Wang and others** ([arXiv 2612.46212](https://arxiv.org/abs/2612.46212)) have weighed the outer planet of TOI-4647 since our first version.
- **G. Cerati** (OrbitSift, [arXiv 2611.14330](https://arxiv.org/abs/2611.14330)) had nine of our small worlds.
- **The DAWN JWST Archive** ([Zenodo 15472354](https://doi.org/10.5281/zenodo.15472354)) had already marked one of our five Webb objects as a failed star.
- **Bram Venemans and colleagues** hunt quasars ([arXiv 1502.01927](https://arxiv.org/abs/1502.01927)). Telescope runs that their paper names photographed seven of our cold failed stars in 2014, and another program did the same with one more in 2015. A team whose name we could not find took a spectrum of WISEA J1528-0914 with the Very Large Telescope in June 2018.
- **Siyi Xu's team** took sharp pictures of two of our dead stars with the Gemini South telescope in 2018 and 2019, and the cold dot beside each one is in them. Their paper of 2020 says of one of the two, WDJ144933.22-302917.93, that a neighbor may spoil its infrared light ([arXiv 2009.00193](https://arxiv.org/abs/2009.00193)). That neighbor is our dot. **Luis Bustabad Alonso** found in December 2026 that the extra light goes away when the neighbors are taken apart ([Zenodo 25382203](https://doi.org/10.5281/zenodo.25382203)). **Alberto Rebassa-Mansergas and colleagues** (2019), **Madurga Favieres and colleagues** (2024) and **Murillo-Ojeda and colleagues** (2026) had measured the extra light of three of the five.
- The wide pair of WDJ144933.22-302917.93 and a red dwarf has been on record since 1960, as LDS 5824 in the lists of **Willem Luyten**. **Kareem El-Badry and colleagues** ([arXiv 2101.05282](https://arxiv.org/abs/2101.05282)) list it, too, and a red dwarf beside WDJ122513.15-332340.87. So these two failed stars would be the third in their group.
- **A. Kraus and colleagues** ([2014](https://ui.adsabs.harvard.edu/abs/2014AJ....147..146K/abstract)), **J. Gagné and colleagues** ([2018](https://ui.adsabs.harvard.edu/abs/2018ApJ...862..138G/abstract)) and **K. Luhman** ([2024](https://ui.adsabs.harvard.edu/abs/2024AJ....168..159L/abstract)) had listed the star 2MASS J04133314-5231586 as a member of a young group. **J. Lee, I. Song and S. Murphy** ([2022](https://ui.adsabs.harvard.edu/abs/2022MNRAS.511.6179L/abstract)) had done the same for 2MASS J19054346-2711254, and K. Luhman for 2MASS J08362751-7421158. Our weights for the dots beside these three stars rest on that. J. Gagné and colleagues also list 2MASS J10521821-3812218, as a candidate member of the young Carina-Near group. If they are right, the dot beside it weighs only half as much as an old one would.
- **C. Reylé** ([2018](https://ui.adsabs.harvard.edu/abs/2018A%26A...619L...8R/abstract)) had listed 2MASS J02254369+3506431 as a very small star. Ours is the dot beside it.
- **L. Moranta and colleagues** ([2022](https://ui.adsabs.harvard.edu/abs/2022ApJ...939...94M/abstract)) had listed 2MASS J11011935+5252233 in a group of stars that failed their own test. **K. El-Badry and colleagues** ([2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.506.2269E/abstract)) had listed a red dwarf right beside it. Ours is another dot, 72 arcseconds from the star.
- **Richard Atkinson** ([skydex.org](https://skydex.org/gaia-dr4-wide-ultracool-companions)) had the dot beside 2MASS J23301685-0838374 on 11 December 2026, and set it aside because one survey gives it another motion than the star. We only measured the motion again, on sharper pictures. It moves with the star.
- **J. D. Kirkpatrick and colleagues** ([2024](https://arxiv.org/abs/2312.03639)) list CD-72 1700 in their census of our nearest neighbors, as a close pair of red dwarfs. **G. Chauvin and colleagues** ([2010](https://arxiv.org/abs/0906.2945)) had looked for cold bodies around it, on pictures that end 7 to 14 arcseconds from the star. Our dot is 27 arcseconds away.
- **M. dal Ponte and colleagues** ([arXiv 2303.15156](https://arxiv.org/abs/2303.15156)) had the cold dot beside 2MASS J01482641-2838507 on their list of failed star candidates in 2023, without the star.
- **The volunteers of Backyard Worlds** and **Yassir Essai** ([Zenodo 25244354](https://doi.org/10.5281/zenodo.25244354)) had some of the failed stars.

## What nearly fooled us

- **The neighbor did it.** In several cases a star 14 to 43 arcseconds away dimmed, and its light leaked into the picture of ours.
- **Pairs of stars.** Two stars that graze each other can look like one star with a planet. A planet can't be as heavy as the partner we then found in the speeds.
- **The star itself.** Spots turn with the star, and magnetic cycles last for years. Both can copy the swing that a planet makes.
- **The camera.** One dip was a glitch in the pointing. Another clean wave came from a detector that had aged.
- **The wrong ruler.** One star's speeds had been measured with the pattern of another kind of star.
- **A star that explodes again and again.** One flare that looked like a passing star with a planet was a small star that erupts.
- **Our own clock.** Three of our programs added the travel time of light twice. The times of the dips were off by up to 8 minutes until we saw it.
- **A clock in somebody's file.** Some of the light curves that we used carry wrong time stamps in a few sectors, by 5 to 6 minutes in one of them. Andrew Roberts's files warn of it, and the skeptic of the third stars measured it and corrected for it.
- **Our own filter.** A flag called "outlier" threw away the brightest pixel of some failed stars. It killed one good candidate, and we had to measure it again.
- **A program that stood still.** The ranges for 24 star weights came from a random walk that never moved. We noticed it hours later and ran it again.
- **A forecast that wasn't one.** We nearly wrote that the newest dip of TIC 158382568 b had come on a date we foretold. Then we saw that one of our own searches had already read that light. So we made a new clock from the four oldest dips alone and tried it on the five later ones. It held.
- **An old copy of a list.** We called 14 planets "on no list" and then found a newer copy. Eight of the 14 were on it.
- **Lists in small places.** Many people keep their finds in a small project on GitHub or in a file on Zenodo. We searched those by star number on the last evening, and 21 rows had to leave "on no list". A search by number doesn't show big tables, though. Two collections with thousands of stars stayed hidden from us until the afternoon of 31 December, and 38 star pairs had to leave as well.

## What we could not check

- ExoFOP, where teams post their candidates, is closed to programs. We read a public copy of its list from 8 December 2026. The list of 19 December was still the same, byte for byte: another hunter wrote down its checksum ([avon-astro](https://github.com/ronak14p/avon-astro-tess-gaia-missed-transits)). But the newest entry is from 21 October 2026, so later posts may be missing.
- Emmanuel B. Cao's list of 32,651 candidates ([Zenodo 24233587](https://doi.org/10.5281/zenodo.24233587)) is locked. Thomas A. Butz Jr. shows only fingerprints of the list ([Zenodo 25393701](https://doi.org/10.5281/zenodo.25393701)).
- The result file of OpenOrbit ([arXiv 2612.30798](https://arxiv.org/abs/2612.30798)) could not be read by a program. Some of our candidates from star positions may be in it.
- Two lists of young cold bodies were closed to us. J. Gagné and colleagues (2026) have a table of 455, and the open copy of the paper ([arXiv 2602.15695](https://arxiv.org/abs/2602.15695)) prints 20. Rena Lee (2024, [arXiv 2312.15792](https://arxiv.org/abs/2312.15792)) gives out the catalog only on request. The dots beside our young stars could be in them. The newest paper of Backyard Worlds (A. Schneider and colleagues 2026) has a long table of cold bodies that we could not read in full. Other dots beside our stars could be in that one.
- We have no telescope. Nothing here was tested with a new observation.

## License and citation

Code: MIT license. Data, text and pictures: [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). The archives ask for their own credit, which is in `DATA_CREDITS.md`. Single values that come straight from ESA's Gaia (star numbers, places, distances, brightness) stay under ESA's license, CC BY-NC 3.0 IGO: free with credit, but not for commercial use.

`CITATION.cff` says how to cite this folder. If you use one row, please also cite the people who took the measurements, and the people named in `list_status`.
