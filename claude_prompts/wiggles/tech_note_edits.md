# WATERHYPERNET -- Wiggles: edits to the technical note

## Goal

Revise `reports/wiggles_technical_note.md` after Kevin Ruddick's first review
(`correspondence/kevin_tech_note_comments1.txt`, eleven numbered comments and
one closing request), and draft a reply to him.

- Kevin calls this "the big picture"; a detailed review may follow.
- He confirms the main point: the corrected formula is what his 2023 eq. 14-15
  meant to say.  None of his comments disputes a result.
- Some comments need only words.  Others ask for something we have not
  computed (the share of the atmosphere, NO₂, a picture of the SRF, tests of
  the Appendix A pattern).  Which of those we take on is JXP's call: see Q&A.
- His closing request: "Can you summarise what we still do not understand and
  whether we have ideas for explaining?"

JXP answered the Q&A on 2026-12-17; the numbered prompts are under
"Prompts / Edits".

## Conventions

Carried over from `wiggles_l1a_prompts.md`, with the changes marked.

- `ocean14`.  Run via `conda run -n ocean14 python ...`.
- **Model (changed).**  Opus 5.5
- **JXP runs git.**  Claude runs no state-changing git command.
- Run scripts **from the repository root**: `python -m hypernet.wiggles.<name>`.
- `pytest -q` after each step.  **255 passed on 2026-12-18** (247 before prompt 2).
- **Tier 2**: the analysis tasks need `$OS_COLOR`.  Do **not** unset it.
- Any calculation goes into a script on disk, not into the chat.
- **The data rule (JXP, 2026-12-15) still holds.**  Kevin's delivery is
  unreleased and must not be shared with Anthropic beyond what the analysis
  needs.
  - Read the delivered files only through scripts on disk.  Print counts, fit
    results and summary statistics.  Never print or paste spectra or long
    arrays into the conversation.
  - No uploads: no artifacts, cloud documents, remote or cloud agents, and no
    external request that carries the data.  Local subagents follow the same
    rule.  Literature searches are fine if they carry nothing of ours.
  - Figures of derived quantities may be opened and checked.  Figures that
    plot delivered spectra are written, checked by script, not opened, and
    listed for JXP.  They live in `$OS_COLOR/hypernet/wiggles/note/`.
- **The note.**
  - After every change run `python -m hypernet.wiggles.note_check`; it checks
    each number against the committed tables.  A new number needs a new row
    there.
  - Figures come from `python -m hypernet.wiggles.note_figures`, into
    `reports/figs/note/`.
  - It stands on its own, and its readers are Kevin, Joel and the HYPERNETS
    team.
- **New scripts** take the prefix `note2_` in `hypernet/wiggles/`.  Reusable
  code goes in the flat modules.  Data intermediates go outside the repo,
  under `$OS_COLOR/hypernet/wiggles/note2/`.
- **Frozen:** `reports/wiggles_interim_report.md`.  Whether the draft Kevin
  read is also kept frozen is question 3.
- **Public pages.**  Every `.md` in `docs/` is published.
  `docs/wiggles_interpolate.md` quotes numbers from the note;
  `hypernet/tests/test_snippet_docs.py` checks that they agree.
- **`CLAUDE.md` is not edited** unless it is important (JXP, 2026-12-16).
- **No reply is sent by Claude.**  Drafts go in `correspondence/` as plain
  text.
- Ask questions in the Q&A section below; log completed work under `## Logs`,
  dated, including what you learned.

## Context

### Where things are

- **The review:** `correspondence/kevin_tech_note_comments1.txt`.  (Prompt #24
  of the L1A doc names `kevin_tech_note_comments.md`; this is the file that
  exists.)
- **The note:** `reports/wiggles_technical_note.md`, draft of 2026-12-16.
  Summary, §1-§9, Appendices A-C, eight figures and five tables.  Figure 6
  shows unreleased spectra and is outside the repo.
- **What we sent with it:** `correspondence/wiggles_reply_l1a.txt`.  It already
  asks Joel about the hardware (Kevin's comment 6), stray light and the
  processor.
- **How we got here:** `wiggles_l1a_prompts.md` (Logs of tasks 19-23), and the
  gate reports `gate_G0.md` and `gate_G3.md`.
- **The 2023 paper:** `context/papers/ruddick2023.pdf`.  Eq. 14 is the
  model-adjusted interpolation; eq. 15 defines the model at an E pixel as the
  convolution with ω_E.  The paper gives no such definition at the L pixel,
  which is the ambiguity Kevin now confirms.
- **Code the edits may touch:**
  - `hypernet/wiggles/note_figures.py` (`fig1` ... `figA1`), `note_check.py`,
    `note_uncertainty.py`.
  - `hypernet/emod.py`: the model irradiance.
  - `hypernet/wiggle_metrics.py`: `second_difference`, the line and away
    masks, `excess`.
  - `hypernet/labcal.py` and the lab scripts of `wiggles_lab_data_prompts.md`:
    the lamp-line data.
  - `hypernet/wiggles/phase3_features.py`, `phase3_ring.py`,
    `l1a_window_pattern.py` and their CSVs.

### Kevin's comments, and what we already know

| # | Kevin says | What we know today | Kind |
|---|---|---|---|
| 1 | The formula is right; his eq. 15 was ambiguous.  Put the formula in the report as an equation. | §4 has it, as a `math` block.  It may not have rendered in what he read (Q1).  It is not written in his notation or next to his eq. 14-15. | text |
| 2 | Does the model neglect the atmosphere?  NO₂?  Scattering and path length?  Are the wiggles from the sun or the atmosphere? | The model has O₂ and H₂O lines (HITRAN) and ozone.  It has **no NO₂** and no O₂-O₂.  Scattering enters only as a fixed air mass of 1.66 for the diffuse part.  All five scored lines are solar, and the O₂ and water bands stay on linear interpolation.  We never computed the two shares. | analysis |
| 3 | Appendix A is hard to follow.  Hypotheses and tests?  A processor bug?  The lab wavelength calibration? | The pattern is fixed in wavelength, not pixel; common to seven instruments and both channels; water vapour explains a third to a half.  Simulated spectra do not show it, so the fit does not make it.  Leading candidate: the solar reference spectrum.  Not tested: another reference spectrum. | analysis + text |
| 4 | The central wavelength matters much less than the width: a useful finding.  But the "pixel grid" is part of the SRF; say central wavelength and width. | The note sets "pixel grids" against "response functions" throughout, also in figure legends and Table 3. | text, figures |
| 5 | Likes the line excess; wants a name that is robust to, or states, the wavelength discretisation. | ρw'' is a second difference over a fixed ± 1 nm in wavelength (linear between pixels), not over pixels.  The window is ± 5 nm.  We never varied either. | analysis + text |
| 6 | Two groups: can Joel trace this to the construction? | Asked in the reply of 2026-12-16.  No answer yet. | none, or one sentence |
| 7 | Figure 2 is new to the ocean-colour community and deserves a published note of its own. | Out of the scope of this note (Q7). | decision |
| 8 | Do we have a lab SRF or only centre and width?  Show what the SRF looks like. | We have the lamp-line spectra and super-Gaussian fits to them; the note shows only widths and an exponent. | figure |
| 9 | Cite Chance et al. (2005) on undersampling; other fields know this. | Not cited.  No search done. | text |
| 10 | ρw is not always smooth: inelastic processes, bidirectional effects in absorption bands.  Care with "chlorophyll fluorescence peak". | The feature we score is the height of ρw at 677-683 nm above a baseline at 660-668 and 703-712 nm; nothing shows it is fluorescence.  Kevin writes 673 nm; the note says 683.  Raman scattering *in the water* fills solar lines in Lw but not in Ed, so it leaves real structure in ρw at the lines.  We never estimated it.  It would be largest in clear water, and is a candidate for the floor at VEIT (§6.5). | text, maybe analysis |
| 11 | Figure 1: "perfectly grey (spectrally flat)", and overlay the E and L SRFs. | The target of Figure 1 is spectrally flat.  The SRFs are easy to add. | figure |
| end | Summarise what we do not understand, and our ideas. | §9 lists open points without hypotheses or tests. | text |

### Decisions carried over (do not reopen without a reason)

- The results of gate G3, the method per instrument, the 0.15 nm threshold and
  the hold-out stay.  This revision adds explanation and checks; it does not
  rescore the test.
- A new check that contradicts a statement of the note is reported in Q&A
  before the note is changed.
- The O₂ and water bands stay on linear interpolation.

### Proposed tasks (a sketch; Setup #0 makes them prompts)

- **A. Words only.**  Comment 1 (the formula beside eq. 14-15, in Kevin's
  notation), 4 (terminology), 9 (references), 10 (the red peak, smoothness of
  ρw), 11 (caption).
- **B. Figures.**  Figure 1 with the two SRFs (11).  A new figure of the lab
  line profiles of E and L with the fitted shapes (8).
- **C. Sun or atmosphere (2).**  Split the predicted wiggle into a solar and an
  atmospheric part, by line and band.  Add NO₂ to the model as a test and
  report its effect for a clean and a polluted column.  Vary the diffuse air
  mass.
- **D. The metric (5).**  Recompute the reduction for steps of 0.5, 1 and 2 nm
  and windows of ± 3, 5 and 8 nm.  Settle the name.
- **E. Appendix A (3).**  A table of hypotheses, what each predicts and what we
  tested.  One new test: the same fit with a second solar reference spectrum.
- **F. Raman scattering in the water (10).**  An estimate of the line filling
  in ρw by site, compared with what is left after the correction.
- **G. What we do not understand.**  Rewrite §9 as open question, hypotheses,
  test.
- **H. Close.**  `note_check`, the docs page, the reply to Kevin and Joel.

## Prompts

### Setup

0. Read JXP's answers in the Q&A below.  Ask a further round only if an answer
   opens a new question.  
   Use Fable.  Log your work.
   
0b. Your readings of my answers are fine. Write the numbered prompts of this section from
   the proposed tasks in "Prompts/Edits', in the order JXP chose, leaving out what was declined.
   Do not edit the note yet.  Log your work.

### Edits

Order: the frozen copy, then the four analyses (their results decide what the
text says), then figures, words, §9 and the close.  Rules for all of them:

- Old numbers stay.  New figures are numbered from 9 and new tables from 6,
  placed where they belong; new sections are subsections or Appendices D
  onward.  Kevin's comments then still point at the right place.
- Each analysis prompt ends with its result in the note (a short paragraph and
  at most one table or figure), with rows in `note_check.py`.  If the result
  contradicts the note, it goes to Q&A first and the note waits.
- Nothing changes a G3 score.  New options in `emod.py` or
  `wiggle_metrics.py` are off by default, with a test that the default output
  is unchanged.
- Every prompt: `note_check`, `pytest -q`, log your work.

1. **Freeze the draft Kevin read.**
   - Copy `reports/wiggles_technical_note.md` to
     `reports/wiggles_technical_note_2026-12-16.md`, unchanged apart from one
     line under the title saying it is the draft of 2026-12-16 that Kevin
     reviewed and where the current one is.
   - Its figure links must still work.  The figures in `reports/figs/note/`
     will be regenerated by later prompts, so copy the eight committed ones to
     `reports/figs/note_2026-12-16/` and point the frozen copy there.
   - Make sure `note_check` checks only the live note.
   - In the live note, change the draft date and add one line naming the
     frozen copy.

   Log your work.

2. **Sun or atmosphere (comment 2, task C).**  Script
   `note2_sun_atmosphere.py`.
   - **The split.**  Compute the predicted wiggle in ρw three ways: the full
     model, the solar spectrum alone (transmittance set to a smooth curve),
     and the atmosphere alone (a smooth solar spectrum).  Report the share of
     each for the five scored lines, the O₂-A, O₂-B and water bands, and the
     400-900 nm range as a whole, for a narrow and a wide instrument.
   - **NO₂.**  Add NO₂ absorption to `emod.py` as an option, off by default.
     Use a published cross section at high resolution (download it to
     `$OS_COLOR/hypernet/ref/`; cite it).  Report the change in the predicted
     wiggle and in Ed for a clean and a polluted column; take the two columns
     from the literature and say where from.  Say in one sentence that O₂-O₂ is
     also absent and why it does not matter here, or show that it does.
   - **Path length.**  Vary the diffuse air mass around 1.66 over a plausible
     range and the solar zenith angle over the range of the 224 sequences.
     Report the change in the predicted wiggle.
   - **On data, if the model says NO₂ matters.**  Rerun the line excess on the
     test half with NO₂ on, labelled as a sensitivity run, not a new score.
   - **In the note:** a subsection of §3 that answers Kevin's three questions
     in his words (does the model neglect the atmosphere, NO₂, sun or
     atmosphere), and one table.

   Log your work.

3. **The metric (comment 5, task D).**  Script `note2_metric_sensitivity.py`.
   - Recompute the reduction of the line excess on the test half, per
     instrument and for the three methods of Table 3, for second-difference
     steps of 0.5, 1 and 2 nm and line windows of ± 3, 5 and 8 nm (nine
     combinations).  The step and the window become arguments with the present
     values as defaults.
   - Report: does the ranking of the methods, the pass or fail of each
     instrument, or the two groups change anywhere in the nine?  The G3 score
     stays the one at (1 nm, ± 5 nm).
   - **In the note:** define the line excess once in full in §6.1, with its two
     lengths and the statement that both are in wavelength, not pixels.  Write
     "line excess (1 nm, ± 5 nm)" in the table headers.  Add the sensitivity
     table, in an appendix if it is long.

   Log your work.

4. **Appendix A: hypotheses and one new test (comment 3, task E).**  Script
   `note2_pattern_reference.py`.
   - **First collect what exists.**  Read `l1a_window_pattern.py`,
     `lab_window_pattern.py` and their CSVs and summaries.  List what each
     already rules out, in particular for Kevin's two suggestions: a bug in the
     processor and the lab wavelength calibration.
   - **The new test.**  Repeat the window fit with a second solar reference
     spectrum.  TSIS-1 HSRS is itself assembled from several high-resolution
     sources, so choose one that does not share its line-shape source, and say
     in what respect it is independent.  Download it to
     `$OS_COLOR/hypernet/ref/` and load it through `refspec.py`.  Report the
     pattern from each reference and their correlation, per instrument and in
     the mean.
   - **If cheap, a second test:** the same fit on lamp lines or on sky radiance
     against direct irradiance, whichever separates "the reference" from "the
     instrument" best with data we hold.  Propose it in Q&A before doing it.
   - **In the note:** rewrite Appendix A in the order observation, hypotheses,
     what each predicts, what we tested, what is left.  One table with a row
     per hypothesis: solar reference, water vapour and other absorbers, lab
     wavelength calibration, processor, the fit itself.  Kevin found the
     appendix hard to follow: lead with what the pattern is and how large, in
     nm, before anything else.

   Log your work.

5. **Raman scattering in the water (comment 10, task F).**
   - **5a, rough estimate.**  Script `note2_raman_rough.py`.  Raman-scattered
     light in Lw comes from shorter wavelengths and a broad band, so it carries
     almost none of the solar line at the wavelength where it emerges, while Ed
     does.  Estimate the bump this leaves in ρw at each of the five scored
     lines: the Raman fraction of Lw (from the literature, as a function of
     wavelength and water type; cite it) times the depth of the line at the
     instrument's resolution.  Turn it into the units of the line excess and
     compare, by site, with what is left after the correction, in particular
     at VEIT and for 122304 (§6.5).  Report the comparison in Q&A.
   - **5b, fuller estimate.**  Unless 5a is far below what is left everywhere:
     compute the Raman contribution with the measured Ed of each sequence and
     a simple water model per site (state its inputs), pass it through the
     same processing, and report how much of the residual line excess it
     explains per instrument.  Say what the estimate leaves out.  Do not
     subtract it from the data and do not change the correction.
   - **In the note:** a paragraph in §6.5 or §9, as the result deserves, and
     the general statement of comment 10 that ρw is not always smooth
     (inelastic processes, bidirectional effects in absorption bands).  If 5b
     changes what §6.5 says about 122304, Q&A first.

   Log your work.

6. **Figures (comments 8 and 11, task B).**  In `note_figures.py`.
   - **Figure 1.**  Overlay the E and L response functions of the instrument
     shown, on their own axis, at the line the figure uses.  Caption:
     "perfectly grey (spectrally flat)".
   - **Figure 9, new: what the SRF looks like.**  The lab lamp-line profiles of
     the E and L channels of one narrow and one wide instrument, at two or
     three lines across the range, normalised, with the fitted super-Gaussian
     and a Gaussian of the same width for comparison, on a linear and a
     logarithmic axis so that the wings show.  It goes in §3 beside Figure 2,
     with a sentence answering Kevin: yes, we have measured line profiles, not
     only centre and width, and this is how far they constrain the wings.
   - **Kevin's terms in the legends** of every figure: "central wavelength" and
     "SRF width" for "pixel grid" and "response function" (see prompt 7).
     Figure 6 is regenerated the same way, checked by script and not opened.
   - Open and check each figure you are allowed to open.

   Log your work.

7. **Words (comments 1, 4, 6, 9, 10, 11, task A).**
   - **1, the formula.**  In §4, set our formula beside eq. 14 and 15 of
     Ruddick et al. (2023) in the notation of that paper: quote the two
     equations, state what eq. 15 leaves undefined at the L pixel, and give
     the one line that completes it.  Say that Kevin confirms this is what was
     meant.  Read the equations from `context/papers/ruddick2023.pdf`, not
     from memory.
   - **4, terminology.**  The central wavelengths are part of the SRF.
     Replace the contrast "pixel grid" against "response function" by "central
     wavelength" against "SRF width" throughout the note, including Table 2
     and Table 3, and keep his sentence that the finding itself is useful: the
     width matters far more than the central wavelength.  Not the code, the
     column names or `docs/`.
   - **6, the two groups.**  One sentence in §3 or §9: the question has gone to
     Joel, no answer yet.
   - **9, undersampling.**  Find Chance et al. (2005) and read it; cite it
     where the note explains the cause, with one or two sentences on how the
     same problem is handled for satellite spectrometers and how our case
     differs (two channels of one instrument, not one channel against a
     reference).  Add other references only if you have read them.
   - **10, the red peak.**  Call the feature of §6.4 by what we measure: the
     height of ρw at 677-683 nm above a baseline.  Do not call it chlorophyll
     fluorescence without evidence; say what else shapes ρw there.  Kevin
     writes 673 nm and the note 683: check which is right for what we measure
     and say so in the reply.
   - Read the whole note once more for anything that the new sections of
     prompts 2-6 now contradict or repeat, and for the Summary, which must
     carry the new results in a sentence each.

   Log your work.

8. **What we do not understand (the closing request, task G).**
   - Rewrite §9 as a table or a list with one entry per open point: the
     question, our hypotheses, the evidence so far, and the test that would
     decide it, with who could do it (us, Joel, the processor team).
   - At least: the two groups of instruments, why 122304 falls short, the
     floor at VEIT, the common wavelength pattern, the wings of the SRF and
     stray light, the O₂ and water bands, and whatever prompts 2-5 left open.
   - Keep the limits of the method apart from the open questions.

   Log your work.

9. **Close (task H).**
   - Run `note_check`, every figure link of the live and the frozen note, and
     `pytest -q`.  If a number quoted in `docs/wiggles_interpolate.md` changed,
     update it there; `test_snippet_docs.py` decides.
   - Update Appendix C (reproducing the note) with the `note2_` scripts and
     the downloaded reference files.
   - Draft `correspondence/wiggles_reply_tech_note1.txt`, plain text, to Kevin
     with Joel in copy, JXP sends it.  His eleven points in his order, each
     answered in two or three sentences with the section of the new draft
     where the detail is; comment 7: thanks, and we are open to publishing
     Figure 2 separately; comment 6: repeats the question to Joel.  It ends
     with the summary he asks for: what we still do not understand and our
     ideas, taken from §9.  It names the frozen draft, so that his numbering
     can be followed.
   - List for JXP the files to commit and any figure not opened.

   Log your work.

## Q&A

### Edits

#### Prompt 2 -- 2026-12-17 (Opus)

1. **No data rerun with NO₂.**  The prompt asked for one only "if the model says NO₂
   matters".  I judged that it does not: even the polluted column (3 × 10¹⁶ cm⁻², the
   Tehran annual mean) changes the predicted wiggle at the five lines by 2.7 % on 122304,
   against the 39-49 % of the wiggle the correction leaves (§6.2).  *Default: no rerun;
   the note says so.  Tell me if you want the sensitivity run anyway.*
>A. No rerun
2. **The two instruments of Table 6** are 122304 (E sharper, 2024-11 calibration) and
   122305 (E ≈ L), the VEIT pair, on their committed grids and SRF-table rows.  *Default:
   keep.  The narrow-E numbers would be similar on 122302.*
>A. Keep

#### Prompt 3 -- 2026-12-17 (Opus)

1. **The verdict on 122304 depends on the step (FYI, not blocking).**  At the gate's
   lengths it falls short (51 % against 54 %), and it falls short in 5 of the 6
   combinations with a 0.5 or 1 nm step.  With a 2 nm step it passes with every window
   (64-68 % against minima of 53-54 %).  This does not contradict the note: G3 was fixed at
   (1 nm, ± 5 nm) and stays.  I wrote it plainly in Appendix D and pointed to it from §6.1.
   It belongs in the reply to Kevin, because his comment 5 asked exactly this.  *Default:
   keep it as written, with no change to the verdict, the Summary or §6.5.  The Summary is
   revised in prompt 7.*

#### Prompt 4 -- 2026-12-17 (Opus)

1. **The second solar reference halves the case for "the reference" (blocking: the note
   waits).**  Appendix A says the leftover structure is the size of the HSRS
   uncertainty, "our leading candidate but not proven".  Refitted against the IAG
   solar flux atlas (Göttingen FTS; independent line shapes), on the same 113 cal
   sequences, comparing from 420 nm (24 windows):
   - The pattern does not go away: 0.10 nm rms against IAG, 0.11 against HSRS.  IAG gives
     a slightly smaller pattern on all 14 instrument-channel pairs (median 0.124 vs
     0.143 nm).
   - The two patterns correlate at 0.57 in the mean and 0.71 per instrument (0.57-0.80).
     About half the variance is shared: 0.08 nm rms (0.065 in the 19 windows free of
     telluric lines).  The rest is specific to each reference, 0.08 nm for HSRS and 0.06
     for IAG.
   - The fit behaves as it should.  The change of the pattern from one reference to the
     other follows the offsets the two references give against each other with no data
     (correlation 0.74; 0.90 with the HSRS envelope).
   - **The largest window of the pattern (410-420 nm, −0.22 nm) is H-delta**, where the
     two references disagree by 0.67 nm.
   - O₂-O₂ is closed: it moves the windows by 0.007 nm rms and changes the common pattern
     from 0.082 to 0.080 nm.

   So the reference accounts for about half of the pattern, not all of it.  A shared
   0.08 nm is either in our instruments (the lab polynomial explains about 20 %) or common
   to the two atlases.  *Default: rewrite Appendix A with this verdict.  The sentence
   becomes: "The solar reference makes about half of the pattern.  Two independent
   solar spectra disagree by as much as the pattern itself, and about 0.08 nm rms is
   common to both and remains unexplained."  Table and draft below.  Say "go" and I
   write it into the note with its `note_check` rows.*

   Draft table (Table A1; fragment checks to be added with it):

   | hypothesis | it predicts | test | result |
   |---|---|---|---|
   | solar reference | the pattern changes with the reference and vanishes with the right one | refit against the IAG atlas (independent FTS) | changes by 0.10 nm rms, as the two references predict; 0.10 vs 0.11 nm; about half shared |
   | water vapour and other absorbers | it follows the slant column | reference × water, O₂, O₃; O₂-O₂; regression on the column | water: a third of the variance in E, half in L; O₂-O₂ 0.007 nm |
   | lab wavelength calibration | each instrument shows its own lab residual | lamp-line residuals of the lab polynomial | about 20 % of the variance (correlation 0.46) |
   | processor | absent before resampling; it moves with the pixels | refit on native L1A; lag between instruments | present on L1A; fixed in wavelength (lag slope 0.02-0.04, 0.4-0.5 if fixed in pixel) |
   | the fit itself | it changes with the SRF shape or the baseline | pseudo-Voigt and super-Gaussian SRFs; quadratic baseline | SRF shape 0.01-0.04 nm; quadratic baseline −13 % (E), −31 % (L) of the variance |

>A. Yes, make these edits to the Appendix A.

2. **A second test (proposed; not run).**  Of the two options, the lamp lines separate
   "reference" from "instrument" best.  They involve no Sun at all.  Sky radiance against
   irradiance does not separate them: both are fitted against the same Sun, and E and Ld
   already share the pattern.  The lamp-line comparison already exists
   (`lab_window_pattern`: about 20 %).  The cheap new test is to split it by line set.
   121222 and 121231 were calibrated with 19 lines (Kr), the others with 13.  If the lab
   calibration made the shared 0.08 nm, the pattern of the two Kr instruments should
   differ from the others' by that much.  It takes about an hour and reads only committed
   CSVs.  *Default: run it, and give it one row in Table A1.  Say "skip" to leave it out.*

>A. Run it

#### Prompt 5 -- 2026-12-18 (Opus)

1. **5a, the rough estimate, against what is left (FYI, not blocking).**
   `note2_raman_rough`, per 1 % Raman share of ρw at 547 nm.  The share falls to 0.2 % at
   412 nm and is flat above 547 nm, the shape of Westberry et al. (2013).  The table gives
   the line excess (1 nm, ± 5 nm) of the Raman structure, and the share at 547 nm that
   would make all of what the correction leaves (medians over the test sequences):

   | site | instrument | Raman excess per 1 % | left after `srf` | share needed |
   |---|---|---|---|---|
   | VEIT | 122304 | 3.2e-6 | 1.6e-4 | 53 % |
   | VEIT | 122305 | 2.3e-6 | 1.1e-4 | 48 % |
   | GAIT | 120242 | 2.2e-6 | 1.1e-4 | 51 % |
   | GAIT | 121222 | 3.1e-6 | 5.6e-5 | 20 % |
   | BEFR | 122302 | 1.6e-6 | 4.4e-5 | 27 % |
   | THFR | 122302 | 1.3e-6 | 4.3e-5 | 33 % |
   | MAFR | 121231 | 1.6e-5 | 1.9e-4 | 11 % |
   | MAFR | 122303 | 9.4e-6 | 3.7e-4 | 42 % |

   Westberry et al. give about 2, 7 and 11 % at 547 nm for eutrophic, mesotrophic and
   oligotrophic ocean water, up to ~25 % in the clearest.  For VEIT and 122304, Raman
   would need twice the clearest ocean's share, so it is not the floor of §6.5.  The rough
   estimate was not far below what is left on 121222 (Garda: 20 %), so I ran 5b.  5b
   computes the share instead of assuming it: 0.01-0.46 % at 547 nm in these waters.  At
   that size Raman makes 0.1-4 % of the line excess left (1.5 % on 122304).  The note now
   says so in §6.5.  *No answer needed unless you want the 5a table in the note; by the
   rule of one table per analysis, it is not.*

#### Prompt 7 -- 2026-12-18 (Opus)

1. **"Ruddick et al. (2023)" now names both methods.**  Once eq. 14 is completed with
   ω_L at the L pixel and Kevin confirms that was meant, our `srf` method *is* eq. 14,
   and `ruddick2023` is only our first-draft reading of it (ω_E on both sides).  In the text
   I now call it "E SRF on both sides", and Table 3 spells out both readings.  The Summary
   heading is now "The correction completes a published formula".  The figure legends
   still read "E SRF on both sides (Ruddick et al. 2023)", and the code still calls it
   `ruddick2023`.  Should the legend drop "(Ruddick et al. 2023)", or become "(eq. 14
   with ω_E)"?  That is one rerun of `note_figures`.
   >A.
2. **Joel's surname.**  §3 says "We have asked the HYPSTAR team (Joel)", because his
   surname appears nowhere in the repo and I did not want to guess.  Please supply it.
   >A.
3. **Chance et al. (2005) and the prompt's framing (FYI).**  In GOME, SCIAMACHY and OMI the
   radiance and the irradiance go through the *same* channel and SRF.  The Fraunhofer
   reference is only used to compute the correction.  So their case is "one channel, two
   wavelength scales", not "one channel against a reference".  The note says it that way.

### At the onset -- 2026-12-17 (Fable)

1. **In what form did Kevin read the note?**  He recommends putting the formula
   in the report "as a mathematical equation", but §4 has it.  If he read the
   raw Markdown, he saw LaTeX source there and for ρw in §1.  *Default: I add
   the formula in his notation next to eq. 14-15 either way, and the next
   version goes to him as a PDF with rendered equations.  Tell me how you made
   the first one, if you did.*
>A. I shared the GitHub link to the markdown.  He should have seen the equation,
but maybe missed it.  Do add his formula.

2. **Which new analyses do we take on?**  Tasks C to F above are new work.
   C, D and the lab figure answer direct questions.  E and F are larger and
   could change what §6.5 and Appendix A say.
   *Default: C, D, the lab figure and E now.  F as a rough estimate only: if
   it comes out far below what is left after the correction, one sentence; if
   it is comparable, I stop and ask.*
>A.  Let us try to do all C, D, E and F.  But we can do F as a rough estimate first

3. **Keep the draft Kevin read?**  His comments refer to its section and figure
   numbers, which will shift.  *Default: copy it to
   `reports/wiggles_technical_note_2026-12-16.md`, frozen, and edit the
   original.  New sections go where they do not renumber the old figures if
   that is possible.*
>A.  Yes, copy it to `reports/wiggles_technical_note_2026-12-16.md`, and edit the original.

4. **How far does Kevin's terminology go (comment 4)?**  "Central wavelength"
   and "SRF width" in place of "pixel grid" and "response function".
   *Default: the note, its figures and `docs/wiggles_interpolate.md`.  Not the
   code, the docstrings or the column names of committed tables.*
>A. Yes, for the note.  Not the code and the rest

5. **The name of the metric (comment 5).**  The second difference already uses
   a fixed ± 1 nm in wavelength, so it does not depend on the pixel spacing.
   *Default: keep "line excess", define it once in full with its two lengths
   (± 1 nm step, ± 5 nm window), write "line excess (1 nm, ± 5 nm)" in table
   headers, and add the sensitivity table of task D.*  The alternative is a new
   short name of your or Kevin's choice.
>A. Use your default

6. **May the lab line profiles be shown (comment 8)?**  They are Joel's lamp
   spectra.  The derived tables are already in the public repository, but no
   lab spectrum is.  *Default: the figure goes into `reports/figs/note/` like
   the others, I may open it, and the reply asks Joel whether he objects.*
>A. Yes, add the figure and you may open it without asking Joel

7. **Figure 2 as a publication of its own (comment 7).**  *Default: not part of
   this revision.  The reply thanks Kevin and says you will come back to it.
   §3 is not expanded for it.*
>A. Yes, thank Kevin and open the possibilty to publish this

8. **Wait for the detailed review?**  Kevin offers one later.  *Default: go
   ahead now and send a second draft; his detailed review is then of that
   draft.*
>A. Go ahead now and we will send a second draft

9. **The reply.**  *Default: one plain-text reply to Kevin (copy Joel) in
   `correspondence/`, answering his eleven points in his order and ending with
   the summary he asks for, written last.  The note carries the detail.*
>A. yes, do that

10. **Authorship.**  The note still says "[Authors and affiliations to be
    agreed]".  *Default: leave it.*
>A. Leave it

### After the answers -- 2026-12-17 (Fable)

No further questions.  My reading of answers 2 and 4 is in the log of Setup #0;
correct it there if it is wrong.

## Logs

### 2026-12-17 -- Doc created (Fable)

- Written for prompt #24 of `wiggles_l1a_prompts.md`.  Read Kevin's review and
  the note; no file other than this one and the L1A doc's log was changed.
- Checked for the Context table, in the code and the 2023 paper:
  - `emod.py` has O₂, H₂O and ozone, no NO₂, no O₂-O₂, and a fixed diffuse air
    mass of 1.66.
  - `wiggle_metrics.second_difference` uses a step in nm, not in pixels.
  - `phase3_features.py` measures the height at 677-683 nm above a two-sided
    baseline.
  - Figure 1's target is spectrally flat.
  - Eq. 15 of the paper defines the model at the E pixel only.
- Learned: the comments file is `kevin_tech_note_comments1.txt`, not `.md`.
- Next: JXP answers the ten questions.  Then Setup #0.

### 2026-12-17 -- Setup #0: the answers read (Fable)

- Read the ten answers.  **No second round**: no answer opens a question that
  blocks the prompts.  Changed files: this one only.
- What the answers decide:
  1. Kevin read the Markdown on GitHub, where the equation renders.  The
     formula is still added in his notation beside his eq. 14-15.
  2. All of C, D, E and F are taken on, and the lab figure.  F starts as a
     rough estimate.
  3. The draft Kevin read is copied to
     `reports/wiggles_technical_note_2026-12-16.md` and frozen; the original is
     edited.  The copy does not exist yet: it is the first numbered prompt.
  4. Kevin's terms ("central wavelength", "SRF width") go into the note only.
  5. "Line excess" stays, defined once in full, written "line excess (1 nm,
     ± 5 nm)" in table headers, with the sensitivity table of task D.
  6. The lab line-profile figure goes into `reports/figs/note/`, and I may open
     it.  The reply does not ask Joel for permission.
  7. Figure 2: the reply thanks Kevin and leaves open that it is published
     separately.  §3 is not expanded.
  8. We go ahead now; Kevin's detailed review will be of the second draft.
  9. One plain-text reply to Kevin, copy Joel, in his order, ending with the
     summary he asks for.
  10. The author line stays as it is.
- Two answers I had to read one way or the other.  Correct me if wrong:
  - **Answer 2, task F.**  I do the rough estimate, report it in Q&A, and go on
    to the fuller estimate unless the rough one is far below what is left after
    the correction.  The rule of "Decisions carried over" still applies: a
    result that contradicts the note is reported before the note changes.
  - **Answer 4.**  "The note" includes its figures (legends) and the headers of
    its Table 3.  `docs/wiggles_interpolate.md` is not changed for terminology.
    I checked it: it never says "pixel grid", and it uses "response function"
    in the ordinary sense, not as one side of the contrast Kevin objects to.
    The note has 24 lines with one of the two terms.
- Learned:
  - `reports/` holds no dated copy of the note yet; the interim report already
    follows the pattern (`wiggles_interim_report_2026-10-15.md`).
  - Tasks C and E need files we do not have: NO₂ cross sections and a second
    solar reference spectrum.  Both are public downloads that carry nothing of
    ours, so the data rule allows them.  Which second reference to use is
    settled inside the prompt for E, not here.
- Next: Setup #0b writes the numbered prompts.

### 2026-12-17 -- Setup #0b: the prompts written (Fable)

- Wrote prompts 1-9 under "Prompts / Edits".  Changed files: this one only.
  The note is untouched.
- JXP confirmed my readings of answers 2 and 4.
- **The order is mine**: the answers set none.  Frozen copy (1), then the
  analyses C, D, E, F (2-5) because their results decide the wording, then
  figures (6), words (7), §9 (8) and the close with the reply (9).  Nothing
  was declined, so tasks A to H are all there.
- Choices made in the prompts that JXP may want to change:
  - New figures count from 9 and new tables from 6, so the numbers Kevin used
    stay valid.  The lab line-profile figure is Figure 9.
  - Prompt 1 also copies the eight committed figures to
    `reports/figs/note_2026-12-16/`.  Without that, the frozen copy would show
    the new figures once prompt 6 regenerates them.
  - NO₂ enters `emod.py` as an option that is off by default; no G3 score is
    recomputed.
  - Prompt 4 allows a second test of the Appendix A pattern, proposed in Q&A
    first.
  - Prompt 7 also covers comment 6 (one sentence) and the 673 against 683 nm
    point.
  - The reply is `correspondence/wiggles_reply_tech_note1.txt`.
- Learned:
  - The note is the Summary, §1-§9, Appendices A-C; Figures 1-8 and A1, with
    Figure 6 outside the repo; Tables 1-5.
  - `lab_window_pattern.py` and its CSVs already exist: the Appendix A pattern
    was fitted on the lab data too.  Prompt 4 starts from that, since it bears
    on Kevin's question about the lab wavelength calibration.
- Next: prompt 1.

### 2026-12-17 -- Edits #1: the draft Kevin read frozen (Opus)

- Run on Opus 5.5: JXP switched the model, so the Conventions line "Fable"
  did not apply to this prompt.
- **New files:**
  - `reports/wiggles_technical_note_2026-12-16.md`: the committed note
    (`ad93105`, 2026-12-16 17:49, the last commit that touched it, so the
    version on GitHub when Kevin read it), with two changes only: a
    "Frozen" line under the author line that links the current draft, and
    the eight figure links repointed to `figs/note_2026-12-16/`.  The diff
    against `git show HEAD:` shows just those.
  - `reports/figs/note_2026-12-16/`: byte-identical copies of the eight
    committed figures (checked with `cmp`).
  - Outside the repo: `$OS_COLOR/hypernet/wiggles/note_2026-12-16/fig6_before_after.png`.
    The prompt did not ask for it, but prompt 6 regenerates Figure 6, and the
    copy keeps the one Kevin received.  It was copied, not opened.
- **Changed:** the live note's draft line now reads "second draft of 17
  December 2026" and names the frozen copy with a link.
- **`note_check`** needed no change: it reads a fixed path,
  `reports/wiggles_technical_note.md`, so it checks only the live note.  The
  two tests that read the note (`test_snippet_docs.py`,
  `test_new_instrument.py`) also use the live path.
- Checks: `note_check` 38 table rows, 37 text fragments, links and figures
  all agree.  Every relative link of the frozen copy resolves.  `pytest -q`:
  **247 passed**.
- Learned: `note_check.figures` fails if any `fig6*` file is in
  `reports/figs/note/`; it does not look at `figs/note_2026-12-16/`, and there
  is no Figure 6 there either.
- For JXP to commit: the frozen note, `reports/figs/note_2026-12-16/` (eight
  PNGs), the live note, this doc.
- Next: prompt 2.

### 2026-12-17 -- Edits #2: sun or atmosphere (Opus)

- **Model only.**  No delivered file was read: the instruments are the committed grids
  (`hypstar_grids.npz`) and `srf_table.csv` rows of 122304 (2024-11) and 122305.  The
  predicted wiggle is Figure 3's: H = E_L(L grid) / I[E_E(E grid)], and ρw''/ρw for a flat
  target is its 1 nm second difference, rms per region.
- **Downloaded** (public, nothing of ours sent), all from the MPI-Mainz UV/VIS Spectral
  Atlas (`uvvis_data/...` is the raw file; `uvvis/...` is an HTML page):
  - `$OS_COLOR/hypernet/ref/no2/`: Vandaele et al. (1998) 294 K, 238-667 nm and
    595-1000 nm (0.5 Torr); also the 220 K file, unused.  Joined at 640 nm, where the
    two files differ by 6 % (pressure-dependent file); NO₂ τ there is ~3e-4, so it does
    not matter.
  - `$OS_COLOR/hypernet/ref/o4/`: Hermans (2011) O₂-O₂ at 298 K, 335-667 nm, and the
    Thalman & Volkamer (2013) peak values (cross-check: 577 nm peak 1.12e-45).
  - Wavelengths taken as vacuum and converted to air.  Not stated in the files; at
    2.5 nm resolution a 0.15 nm error would not change the result.
- **Code.**
  - `emod.py`: `no2_cross_section`, `no2_transmittance`, `o4_column` (exponential
    atmosphere, H = 8 km: 1.14e43 cm⁻⁵), `o4_cross_section`, `o4_transmittance`, and
    `build_emod(no2_column=None, o4=False)`.  The defaults leave the model and its cache
    key unchanged; with an option on, the key gets a suffix.  SHA-256 checked on load.
  - `tests/test_emod.py`: three new tests (O₂-O₂ column; the cross sections; default
    unchanged, options deepen T, own cache key).
  - `hypernet/wiggles/note2_sun_atmosphere.py` → `note2_sun_atmosphere.csv` (500 rows).
    Runs in seconds once the model cache exists.
  - `note_check.py`: `sun_atmosphere()` rebuilds Table 6 (9 rows) and 8 fragments of
    §3.1, and asserts the two qualitative claims ("at most a tenth", "half or more at 75°").
- **Results** (122304 / 122305):
  - Split: at the five lines the sun alone gives 100 % of the predicted wiggle and the
    atmosphere alone 4 % / 9 %; in the O₂ and water bands the atmosphere alone gives
    97-103 %, the sun 5-29 %.  Over 400-900 nm, 75 % sun and 67 % atmosphere on 122304,
    32 % and 97 % on 122305.  10 against 20 nm smoothing: no share moves by 2 points.
  - NO₂: polluted column changes Ed's shape by 2.8 % (400-700 nm) but the predicted
    wiggle at the lines by 2.7 % / 1.8 %; clean column ≤ 0.3 %.  So no data rerun (Q&A).
  - O₂-O₂: 1.7 % in Ed, 0.1 % in the wiggle at the lines.
  - Path: diffuse air mass 1.0-3.0 changes the wiggle at the lines by ≤ 0.5 % (122304),
    SZA 20-60° by ≤ 1.3 %, 75° by 4.9 %; in the gas bands by ≤ 6 %, 8-19 % and ≥ 50 %.
- **In the note:** new §3.1 "Sun or atmosphere?" with Kevin's questions as bold leads, and
  Table 6.  No old section, figure or table number changed.  Six new references (Dirksen
  2011, Hermans 2011, Huber 2026, Kasten & Young 1989, Keller-Rudek 2013, Vandaele 1998)
  and one Appendix C row.
- **Sources of the two NO₂ columns.**  I could not find the commonly quoted "1-5 × 10¹⁵"
  stratospheric range in the WMO 1985 assessment text, so the clean column cites Dirksen
  et al. (2011): OMI and ground stations agree within 0.3 × 10¹⁵, which is 13 %, so a
  typical stratospheric column of about 2-3 × 10¹⁵.  The polluted one is from the
  abstract of Huber et al. (2026): Tehran > 30 × 10¹⁵ annual mean.
- Checks: `note_check` 47 table rows, 45 fragments, all agree.  `pytest -q` **250
  passed**.
- Learned:
  - §1 and Figure 1's caption say "model solar spectrum", the phrase that misled Kevin.
    Prompt 7 should change it to "model irradiance" with a pointer to §3.1.
  - Appendix B already says that the O₂-band mismatch depends on the light path; §3.1's
    path-length numbers back that up.
- For JXP to commit: `hypernet/emod.py`, `hypernet/tests/test_emod.py`,
  `hypernet/wiggles/note2_sun_atmosphere.{py,csv}`, `hypernet/wiggles/note_check.py`,
  the note, this doc.
- Next: prompt 3.

### 2026-12-17 -- Edits #3: the two lengths of the line excess (Opus)

- **Code.**  The window became an argument, with gate G3's value as the default:
  `wiggle_metrics.gate_masks(wave, half=HALF)`, `phase3_metrics.metrics(..., h, half)` and
  `phase3_prediction.line_sets(wave, half)`.  The step `h` already was one.  New test
  `test_gate_masks_window_argument` (the default equals 5 nm; 3 and 8 nm nest).
- **Script** `hypernet/wiggles/note2_metric_sensitivity.py`, 9 combinations (0.5, 1,
  2 nm) x (± 3, 5, 8 nm):
  - Measured: the 111 reproduced test sequences, methods `linear`, `linear_scaled`,
    `ruddick2023` and `srf`, read from the `phase3_recompute` rho_w parquet through the
    script (counts and medians printed only).
  - Predicted: the Phase 1 twin (`phase1_prediction.retrievals`), `realistic` only, dFWHM
    0.2-0.7 nm.  A custom `e_srfs` returns no E SRF for the other scenarios, so they cost
    nothing.  Same seeds as before.
  - Verdicts: G3's four checks per combination (`phase3_g3_numbers` constants).
  - **Reproduction at (1, 5):** measured reductions within 3e-5 of
    `phase3_vs_prediction.csv`, minima within 4e-5, twin reductions identical.
  - Outputs: per sequence `$OS_COLOR/hypernet/wiggles/note2/metric_sensitivity.parquet`;
    committed `note2_metric_sensitivity{,_summary,_prediction}.csv`.  `--reuse` reruns the
    verdicts from them.  The full run takes about 5 min with 12 workers.
- **Results:**
  - Ranking on the narrow-E instruments: srf > linear > eq. 14 in all 9.  Eq. 14 changes
    the excess by −7 to 0 %.
  - Two groups: the line/away ratio under linear separates them in all 9.
  - 122302 passes in all 9.  122304 falls short in 5 of the 6 combinations with h ≤ 1
    and passes at h = 2 (see Q&A).
  - The `most` and `away` checks pass everywhere.
  - E ≈ L: the order of the three methods is noise.  The dropped `linear_scaled` step
    fails no-harm somewhere in 8 of the 9 combinations, on 121231 in 6.
  - 0.5 nm is one pixel (L spacing 0.486-0.487 nm, from the committed grids): the lines
    stand out less there and the minimum moves with the window.
- **In the note:**
  - §1 now describes the line excess in words and points to §6.1.
  - §6.1 has the full definition, both lengths in wavelength, and one sentence on
    Appendix D.
  - "(1 nm, ± 5 nm)" is in the headers of the Summary table and Table 4.  Table 6's
    caption says "1 nm step".
  - New **Appendix D** with Table D1 and five points.  One Appendix C row.
- `note_check.metric_sensitivity()` rebuilds Table D1 (9 rows) and 9 fragments.  It
  asserts the qualitative claims (ranking, groups, 122302 always passes, 122304 passes at
  every 2 nm combination, exactly one marginal pass below 2 nm, 111 sequences per
  combination, a single pixel spacing).  Result: 56 table rows, 54 fragments, all agree.
  `pytest -q` **251 passed**.
- Learned:
  - The no-harm check in G3 is on `linear_scaled`, which was dropped; the delivered
    product on the E ≈ L instruments is plain linear.
  - The twin's minimum at h = 0.5 nm depends strongly on the window (13 to 36 % on
    122302).
- For JXP to commit:
  - `hypernet/wiggle_metrics.py`
  - `hypernet/wiggles/phase3_metrics.py`, `phase3_prediction.py`
  - `hypernet/wiggles/note2_metric_sensitivity.py` and its three CSVs
  - `hypernet/wiggles/note_check.py`
  - `hypernet/tests/test_wiggle_metrics.py`
  - the note, this doc
- Next: prompt 4.

### 2026-12-17 -- Edits #4: the pattern against a second solar reference (Opus; note waits)

- **What was already known**, from the L1A task 7, lab task 4 and Phase 2 #9b logs:
  - Processor: the pattern is present on native L1A, so L2 resampling does not cause it.
    It is fixed in wavelength (lag slope 0.04/0.02), not in pixel.
  - Lab calibration: the lamp-line residual of the lab polynomial explains about 20 %
    (`frac_removed_v2` 0.21).
  - Detector gains: undoing them doubles the pattern.
  - SRF shape: 0.01-0.04 nm; R² < 0 in cross-validation.
  - Ring effect and cloud: nothing follows the sky index.
  - Kurucz is not independent of HSRS (Kitt Peak), and it makes the pattern worse.
- **Second reference: the IAG solar flux atlas** (Reiners et al. 2016, A&A 587, A65):
  - Disk-integrated, from the Göttingen FTS, 405-1065 nm, normalised to the continuum.
    It carries Göttingen's telluric lines.
  - It is independent of HSRS in its line shapes and relative depths, which come from a
    different instrument, site and reduction.
  - The telluric-corrected version (Baker et al.) is no longer online.
  - The file is in `$OS_COLOR/hypernet/ref/iag/` (169 MB, SHA-256 in `refspec`), with an
    npz cache next to it.
  - New: `refspec.load_iag(wmin, wmax, step, frame)` and `fetch_iag`, with tests
    `hypernet/tests/test_refspec.py` (Na D in air, the vacuum-air step at Hα).
- **Script** `hypernet/wiggles/note2_pattern_reference.py`:
  - It uses `l1a_window_pattern`'s fit, jobs and SRF widths unchanged, on E and Ld.
  - Variants: `hsrs` and `telluric` (they reproduce the committed fits to 3e-6 nm),
    `telluric_o4`, `iag` and `iag_env` (with the 10 nm HSRS envelope).
  - Synthetic offsets with no data: `ref_only` is IAG fitted against HSRS; `tell_shift`
    and `o4_shift` are the telluric and O₂-O₂ offsets.  Windows whose telluric offset is
    under 0.02 nm are classed "clean".
  - Outputs: `$OS_COLOR/hypernet/wiggles/note2/pattern_reference_fits.parquet`, and the
    committed `note2_pattern_reference{,_summary,_instruments}.csv`.
  - A refit takes about 10 min with 12 workers.  Without `--refit` the script only reads
    the parquet.
- **Results:** in Q&A Prompt 4.  In short, the reference accounts for about half of the
  pattern.  0.08 nm rms is shared by the two atlases, O₂-O₂ is closed, and H-delta is
  the largest window.
- Learned:
  - At 2.5 nm resolution, two good solar atlases disagree on window centroids by 0.12 nm
    rms, as much as the pattern.
  - The IAG continuum normalisation is not usable in the cores of the Balmer lines:
    410-420 nm alone gives 0.6-0.7 nm.
  - An envelope taken from HSRS must be broad (10 nm, not 3 nm).  At 3 nm it copies HSRS
    blanketing and moves windows by 0.06 nm.  At 10 nm it still takes in IAG's own O₂-B
    band and moves the 665 and 675 nm windows.
- **Not done, waiting on Q&A Prompt 4:** the Appendix A rewrite, its `note_check` rows
  and its Appendix C row.  The note is unchanged.  `note_check`: 56 rows, 54 fragments,
  all agree.  `pytest -q` **253 passed**.
- For JXP to commit:
  - `hypernet/refspec.py` and `hypernet/tests/test_refspec.py`
  - `hypernet/wiggles/note2_pattern_reference.py` and its three CSVs
  - this doc
- Next: the Appendix A rewrite after the Q&A answers; then prompt 5.

### 2026-12-17 -- Edits #4, continued: lamp-line sets and Appendix A (Opus)

- JXP answered Q&A Prompt 4: make the Appendix A edits, and run the lamp-line test.
- **Script** `hypernet/wiggles/note2_lamp_lines.py`:
  - It reads only the note2 fits parquet (derived offsets) and committed CSVs.
  - Per-instrument patterns (E and Ld averaged, 24 windows from 420 nm), against HSRS
    and IAG.
  - D is the rms of the Kr pair (121222, 121231; 19 lines) minus the other five (13
    lines), compared with all 21 pairs.  Lab prediction from `lab_window_pattern.csv`
    (`lab_v2_det`).
  - Output `note2_lamp_lines.csv`.
- **Result:**
  - D = 0.066 nm against HSRS (3rd of 21; other splits 0.034-0.081) and 0.043 nm against
    IAG (10th of 21).
  - The lab prediction is 0.003 nm, correlation −0.03/−0.19.
  - Each Kr instrument follows the median pattern like the others (0.97 and 0.82 against
    0.87-0.90).
  - So the line set does not matter.  The test is weak, because both sets contain the Xe
    lines that dominate the lab residual.  The note says so.
- **Appendix A rewritten**, in the order: what it is (0.12 nm rms, up to 0.22 nm, under
  half a pixel, common to all), Figure A1, Table A1 (six hypotheses: solar reference,
  absorbers, lab calibration, lamp-line set, processor, the fit), a paragraph on IAG's
  independence and the weak line-set test, and what is left.
  - What is left: the reference makes about half; 0.08 nm rms is shared and unexplained.
  - It proposes a tunable-source lab scan as the deciding test.
  - Reference Reiners et al. (2016) added.  One Appendix C row.
- `note2_pattern_reference.csv` now keeps all 27 windows (outer join), so the Hδ window's
  synthetic offset is on file.
- `note_check.pattern_reference()` rebuilds Table A1 (6 rows) and 6 fragments.  It asserts:
  - the shared fraction is 0.4-0.6, and IAG's pattern is smaller than HSRS's;
  - the lab share is 0.2 ± 0.03;
  - the Kr ranks are neither first nor last, and the lab prediction is under 0.01 nm;
  - the 415 nm window is within 5 % of the pattern's maximum.

  The old fragments ("0.12 nm rms, up to 0.22 nm", "explain a third…") are still matched.
  Result: 62 rows, 60 fragments, all agree.  `pytest -q` **253 passed**.
- Corrections to earlier logs:
  - The second lag slope is 0.015 (written 0.02 before); the note says 0.01.
  - The smallest SRF-shape pattern rounds to 0.00 nm, so the note says "at most 0.04 nm".
- For JXP to commit:
  - `hypernet/wiggles/note2_lamp_lines.py` and `note2_lamp_lines.csv`
  - `note2_pattern_reference.py` and its CSV again
  - `hypernet/wiggles/note_check.py`
  - the note, this doc
  - plus the files listed in the entry above
- Next: prompt 5.

### 2026-12-18 -- Edits #5: Raman scattering in the water (Opus)

- **Literature.**
  - Westberry, Boss & Lee (2013, Appl. Opt. 52, 5552-5561), read from the copy on the
    Oregon State repository.  Raman light is ≤ 10 % of Rrs below 500 nm and up to ~25 %
    beyond in the clearest water.  From MODIS, ~2 % at 412 nm, and 11/7/2 % at 547 nm for
    oligotrophic, mesotrophic and eutrophic water.  Eq. 7 (single scattering plus a
    higher-order bracket) and a_R = 2.7e-4 (λex/488)^-5.3 m⁻¹ (Bartlett et al. 1998).
    Their eq. 7 underpredicts HydroLight (slope 0.82, mean bias about −43 to −50 %).
  - The repository copy of Lee et al. (2013, JGR 118) refused the fetch (403).  Its RF
    coefficients are not used.
- **5a** `hypernet/wiggles/note2_raman_rough.py`:
  - The Raman source: HSRS photons per cm⁻¹ at the excitation wavenumbers, correlated with
    Walrafen's four Gaussians (HydroLight centres 3250/3425/3530/3625 cm⁻¹, FWHM
    210/175/140/140, weights 0.41/0.39/0.10/0.10).  A single 3400/400 Gaussian changes the
    excess by 1 %.
  - Structure RF·ρw·(q/smooth(q) − 1), with q = S_X/E_X through each instrument's L SRF.
  - Excess with `wiggle_metrics` on the 111 test sequences, against the `phase3_metrics`
    excess.  Output `note2_raman_rough.csv`.
  - A sign error in the emission mapping (ν_em = ν_j − s_min) was caught by the source's
    coverage (it stopped at 606 nm).  New tests in `hypernet/tests/test_raman_rough.py`:
    coverage, smoothness, and a single synthetic line at 400 nm appearing at 463.0 nm.
- **5b** `hypernet/wiggles/note2_raman.py`:
  - Per test sequence: Westberry eq. 7 with the sequence's measured Ed (smooth ratio of
    `ed_srf` to HSRS, held below 395 nm) and QAA v6 a and b_b from its own smoothed
    `refl_srf` (IOCCG a_w and Zhang 2009 b_bw via `ocpy`; S = 35, 0 at Garda; 20 °C).
  - Through the L SRF, divided by `ed_srf`, and scored with gate G3's masks.  It asserts
    that the measured excess reproduces `phase3_metrics` exactly.
  - Output `note2_raman.csv`.
  - Results (medians):
    - Modelled Raman share at 547 nm: 0.01 % (Gironde) to 0.46 % (122305).
    - Raman excess / excess left: 0.1-4.0 % (122304 1.5 %, 122305 3.1 %).
    - Share of the squared excess left at the modelled size: ≤ 1.8 %.
  - The Raman ρw'' correlates with the residual at 0.09-0.29 on every instrument.  A
    best fit would want a Raman share of 4-12 % at 547 nm and take 13-45 % of the squared
    excess.  It wants as much in the Gironde, where the modelled share is 0.01 %: the
    projection catches any line-shaped residual and is no evidence for Raman.
  - Left out (in the docstring): the band's spectral weights other than a_R, multiple
    scattering beyond the bracket, angles and the sky's Ring filling, the atmosphere's
    lines at excitation, CDOM and chlorophyll fluorescence, and QAA's error in turbid and
    dark water.
  - Nothing is subtracted from the data, and the correction is unchanged.
- **In the note:**
  - §6.5 gains a bullet, "Raman scattering in the water is too weak to make it".  This
    does not change the verdict on 122304, so no Q&A was needed.
  - §9 gains "ρw is not always smooth" (inelastic processes; bidirectional effects in
    absorption bands; Raman is far too weak; the others are not estimated).
  - References Westberry et al. 2013 and Lee et al. 2002.  One Appendix C row.
- `note_check.raman()`: 2 fragments; asserts every ratio < 5 %, and at the Gironde a
  Raman share < 0.1 % with a positive correlation.  Result: 62 rows, 62 fragments, all
  agree.  `pytest -q` **255 passed**.
- Learned:
  - The phase3 rho_w parquet has `ed_srf`, `nosc_srf` and `refl_srf` per sequence; the
    metric uses `nosc_*`.
  - `emod` starts at 380 nm, so Raman excitation for 430 nm needs HSRS directly.
  - `ocpy` (user's package, in `ocean14`) has the IOCCG a_w table and the corrected
    Zhang et al. (2009) scattering.  It has no QAA.
- For JXP to commit:
  - `hypernet/wiggles/note2_raman_rough.py` and `note2_raman_rough.csv`
  - `hypernet/wiggles/note2_raman.py` and `note2_raman.csv`
  - `hypernet/tests/test_raman_rough.py`
  - `hypernet/wiggles/note_check.py`
  - the note, this doc
- Next: prompt 6.

### 2026-12-18 -- Edits #6: figures (Opus)

- **Figure 1** has a new panel (c): the SRFs of the E and L pixels nearest the G band,
  on their own axis, from the SRF table (E flat-topped, p 2.50).  The legend gives each
  central wavelength and SRF width.  They differ by 0.05 nm and 0.32 nm.
  - Panel (b) and the caption say "perfectly grey (spectrally flat) target".
  - `note_figures.csv` now keys Figure 1's maximum errors by method code (`linear`,
    `ruddick2023`, `srf`).  The new legend names both began with "E", which had made a
    duplicate key.  It also stores the L − E differences directly, because `%.4g`
    rounds central wavelengths to 0.1 nm.
- **Figure 9, new** (`fig9`, `lab_profile`), `reports/figs/note/fig9_lab_srf.png`:
  - Lab lamp lines (Joel's `lamp_vnir.dat`, read through `labcal`) for 122304 (narrow E)
    and 122305 (E ≈ L), epoch 2023_01, E and L, at Hg 435.8, Hg 546.1 and Ar 763.5 nm.
  - Each line is refitted as `lab_srf.csv` was (±7 px) and plotted over ±11 px.  An
    assert checks the FWHM against `lab_srf.csv`; all 12 agree to 0.001 nm.
  - Linear and log panels, with the super-Gaussian, a Gaussian of the same FWHM and the
    noise level.  Xe 881.9 nm is left out: χ² of 10⁴-10⁵ (saturated or blended).
  - Findings:
    - 122304 E: p 2.6-2.8.  The others: 2.0-2.5.
    - The Hg lines reach a noise level of 0.2-0.3 % of the peak, Ar only 6-9 %.
    - Beyond ±4 nm the profile differs from the baseline fitted within ±3.4 nm by −2.5 to
      +1.4 % of the peak: above it in L for the Hg lines, below it in E.  So the wings
      below ~2 % are not constrained, and a far SRF wing cannot be told from lamp light.
    - 122304 E also falls off steeply on its red side (slightly asymmetric).  Not put in
      the note.
  - In §3 after Figure 2: a paragraph "What the response functions look like" and the
    caption.
- **Kevin's terms in the legends:**
  - Methods: "E SRF on both sides (Ruddick et al. 2023)" and "E and L SRFs (this note)".
  - Figure 3: "different SRF widths" / "different central wavelengths".
  - Figures 2 and 4: "SRF width".
  - Figure 8: "SRF width and shape" / "central wavelengths (wavelength scale)".
  - The captions of Figures 1-5, 7 and 8 follow their legends.  The rest of the text is
    prompt 7's.
- **Figure 7(a)** is now "Red peak: ρw at 677-683 nm above its baseline" (the
  `phase3_features` definition), and so is its caption.  This anticipates prompt 7's
  comment 10, so the figure is not made twice.
- Figure 8's "Ca H/K" label was clipped at the left edge; it is moved in.
- Figure 6 was regenerated and passed its script checks (curves [2, 2, 1, 2, 2, 1], all
  finite, inside the axes).  Not opened.  Every other figure was opened and checked.
- `note_check`:
  - The caption order is now 1, 2, 9, 3, … (Figure 9 sits beside Figure 2).
  - `figure_numbers()` adds 4 fragments from `note_figures.csv` (the Figure 1 differences,
    the exponent ranges, the noise levels, the far-level spread).  It asserts that
    122304 E's p exceeds all the others, and that the far level has both signs.
  - It caught a misread range in my draft (2.3 written for 2.5).
  - Result: 62 rows, 66 fragments, all agree.  `pytest -q` **255 passed**.
- For JXP to commit:
  - `hypernet/wiggles/note_figures.py` and `note_figures.csv`
  - `reports/figs/note/*.png` (fig1-5, 7, 8, A1 redrawn; fig9 new)
  - `hypernet/wiggles/note_check.py`
  - the note, this doc
- Next: prompt 7.

### Edits #7 -- 2026-12-18 (Opus)

- **1, the formula.**  Read eq. 11-15 from `context/papers/ruddick2023.pdf` (pdftotext).
  §4 now quotes eq. 14 and 15 in the paper's notation (E_MINT, w_LIN^j, λ_cE^i, λ_cL^j,
  ω_E^i).  It says that eq. 15 defines E_mod only at λ_cE^i, so E_mod(λ_cL^j) is left
  undefined, and gives the completing line with ω_L^j.  It maps the result onto M_L, M_E
  and says Kevin confirms this is what was meant.  Table 3 now names the two readings.
  "eq. 14 of 2023" is now "E SRF on both sides" in §5, the Table 4 header, the Table D1
  header and caption, and Appendix D.  The Summary paragraph on the formula is rewritten
  (Q&A 1 on the figure legends).
- **4, terminology.**  The "pixel grids" / "response functions" contrast is now "central
  wavelengths" / "SRF widths": in the Summary, §1 (new opening sentence: the SRF is the
  whole description, set by central wavelength, width and shape), §3 and its Table 2
  title, §5 and Table 3's columns.  "model solar spectrum" is now "model irradiance", in the
  Summary and in the Figure 1 caption, which points to §3.1.  Where "response function"
  means the whole SRF (budget rows, §8, Appendix A), I left it.  The code, column names
  and `docs/` are untouched.
- **6, the two groups.**  One sentence in the §3 two-groups bullet: the question is with
  the HYPSTAR team (Joel), no answer yet (Q&A 2 for his surname).
- **9, undersampling.**  Chance, Kurosu & Sioris (2005) came from NASA NTRS
  (20050010073), saved in its own folder in the scratchpad, and I read it with pdftotext.
  §1 now has a paragraph on it.
  - Their correction: convolve the high-resolution solar spectrum with the instrument
    function, sample it on the radiance grid directly and via the irradiance grid, and take
    the difference.  The idea is the same as eq. 14 of R2023.
  - Their result: 2.8 pixels per FWHM nearly removes the problem for a Gaussian, but not
    for OMI's asymmetric function at 3.0.
  - HYPSTAR has 4-6 pixels per FWHM (Table 2 widths / 0.49 nm), consistent with the small
    share from central wavelengths.
  - Our case differs: two channels with their own SRFs.
  - Reference added.  No other reference was added.
- **10, the red peak.**  The window is defined in `phase3_features`: PEAK (677, 683),
  BASE (660-668, 703-712).  The red peak is the mean ρw over 677-683 nm, centre 680 nm, so
  neither 673 nor 683 is the "wavelength" of what we measure.  683 nm is the upper edge of
  the window, which stops before O₂-B.
  - Kevin's 673 nm does not match our window.  For the reply: we measure 677-683 nm and
    centre 680, and we now call it the red peak, not fluorescence.
  - The §6.4 bullet now explains the definition, the ~25 nm-wide emission, and chlorophyll
    absorption near 675 nm and water absorption beyond 700 nm.
  - The Summary bullet also now calls it the red peak.
  - Still to fix in prompt 9: "fluorescence peak near 683 nm" in
    `docs/wiggles_interpolate.md:451`.
- **Summary.**  One sentence each for the new results:
  - sun vs atmosphere (§3.1);
  - flat-topped lab SRFs (Figure 9);
  - Appendix D;
  - Raman ≤ 4 %;
  - the common wavelength pattern / IAG (under "What remains open").
- **Read-through.**  "Real features": the §6.4 fragment changed.  No other contradiction
  found.  §9 still says "Why are three instruments sharper in E? We do not know".  That
  stands, and prompt 8 rewrites §9.
- **note_check.**  New constant `PIX = 0.49`, plus fragments for pixels per FWHM and for
  the Raman ≤ 4 % Summary sentence.  Two fragments were reworded to follow the text.
  Result: "62 table rows, 68 text fragments, links and figures: all agree".  pytest:
  **255 passed**.
- Scratch: `p7_edits.py`, `p7_sec4.md`, and Chance's PDF/text, in the session scratchpad.
  Lesson: `conda run` does not pass a heredoc on stdin to python, and fails silently.
  Write a script file.
- Files changed: the note, `hypernet/wiggles/note_check.py`, this doc.
- Next: prompt 8 (§9), when asked.

### Edits #8 -- 2026-12-19 (Opus)

- **§9 rewritten** in two parts.
  - **§9.1 Limits of the method:**
    - 122304's miss, and the 2 nm step from Appendix D;
    - lines that still stand out;
    - 120242's small sample;
    - near-infrared widths;
    - the O₂/water bands left on linear interpolation;
    - no independent check;
    - a new instrument needs its SRFs.
  - **§9.2 What we do not understand:** nine questions. Each has hypotheses, what we know
    so far, the test that would decide it, and who could run it (us, the HYPSTAR team, the
    processor team):
    1. the two groups;
    2. 122304 against its prediction;
    3. the floor at VEIT;
    4. the common wavelength pattern;
    5. SRF wings and stray light;
    6. the O₂ and water bands (with the angle question from the old last bullet);
    7. the wiggles of the four E ≈ L instruments;
    8. inelastic processes other than Raman (CDOM and chlorophyll fluorescence, not
       estimated);
    9. use inside the processor.
- **New evidence, from tables already committed** (`phase3_vs_prediction_common.csv`,
  `_floor.csv`):
  - At GAIT, the residuals of 120242 and its equal-channel neighbour 121222 correlate at
    0.16 after the correction, against 0.70 at VEIT, so the floor is not found at every
    site.
  - 120242 has only 9 sequences.  It is now in question 3, with a `note_check` fragment.
- **Exponent.**  No run with the laboratory exponent exists (`phase3_vs_prediction_shape`
  has only the table, told_gauss and truth_gauss cases).  So it is proposed as the test
  for question 2, not reported.
- **Question 1.**  I kept the hypotheses neutral ("optics or alignment of the E channel
  between builds").  The evidence: the groups follow neither the serial number nor the
  calibration date.
- **Your §3 edit.**  You rewrote the Joel sentence yourself ("The HYPSTAR team (e.g. Joel)
  should consider…"), so I left §3 alone.  Q&A 2 of prompt 7 is answered by that.  §9.2
  says "the HYPSTAR team".  The two blank-ish lines after that bullet contain trailing
  spaces.  Harmless.
- **Summary** pointer is now §9.2.
- **`note_check`:**
  - new `open_questions()` (3 fragments);
  - a Raman fragment for "at most 3.1 %" at VEIT;
  - result: "62 table rows, 72 text fragments, links and figures: all agree".
  - pytest: **255 passed**.
- **Files:** the note, `hypernet/wiggles/note_check.py`, this doc.  Scratch: `p8_*.py`,
  `p8_sec9.md` in the session scratchpad.
- **Open from prompt 7:** Q&A 1 (figure legends) is still unanswered.
- **Next:** prompt 9 (close), when asked.

### Edits #9 -- 2026-12-19 (Opus)

- **Checks.**  `note_check` now also checks every link of the frozen draft
  (`FROZEN`, new `targets()`; `links()` uses it).  Its 8 figure links into
  `figs/note_2026-12-16/` all resolve.  The docstring now says Figures 1-9.
  - Result: "62 table rows, 72 text fragments, links and figures: all agree".
  - pytest: **255 passed**.
- **docs/wiggles_interpolate.md.**  No quoted number changed (`test_snippet_docs`
  passes).  Two statements contradicted the new note, and I changed them:
  - the formula paragraph now says the method is eq. 14 completed with the L
    response, as intended; `ruddick2023` is the reading with the E response on both
    sides;
  - "chlorophyll fluorescence peak near 683 nm" is now the red peak (677-683 nm above its
    baseline).
  - "modifies" became "completes" in the reference line.
  - Prompt 7 kept `docs/` out of the *terminology* change; these two are facts Kevin
    corrected, not terms.  Revert them if you prefer the page untouched until the
    second draft is agreed.
- **Appendix C.**  New rows:
  - the §9.2 floor tables;
  - the lab SRFs of Figure 9 (`hypernet/labcal.py`, team's lamp files not in the
    repository);
  - `note_figures.csv`;
  - the downloaded reference files: HSRS and IAG (`refspec.py`), ozone (Serdyuchenko
    2014), NO₂ (Vandaele 1998) and O₂-O₂ (Hermans 2011) (`emod.py`), all SHA-256
    checked under `$OS_COLOR/hypernet/ref/`; HITRAN via `hapi`; pure water via `ocpy`.
  - Serdyuchenko et al. (2014) added to the references (AMT 7, 625-636; checked on the
    journal page).
- **Header.**  It now reads "second draft of 19 December 2026".
- **Reply.**  `correspondence/wiggles_reply_tech_note1.txt`, plain text, to Kevin, cc Joel.
  - It names the frozen draft as an attachment.
  - It answers his 11 points in order, each with the section of the second draft.
  - Point 6 repeats the question to Joel.  Point 7 thanks him and says we are open to
    publishing Figure 2 separately.
  - It closes with the §9.2 summary.
  - The sign-off "Xavier" is a guess; change it as you like.
  - Not sent: JXP sends it.
- **Still open.**  Q&A 1 of prompt 7 (figure legends "(Ruddick et al. 2023)") is
  unanswered.  The figures were not redrawn in prompts 7-9.
- **Figures not opened:** none were made in prompts 7-9.  Figure 6
  (`$OS_COLOR/hypernet/wiggles/note/`) is still unopened by rule.
- **To commit:** `reports/wiggles_technical_note.md`, `docs/wiggles_interpolate.md`,
  `hypernet/wiggles/note_check.py`, `correspondence/wiggles_reply_tech_note1.txt`, this
  doc.
