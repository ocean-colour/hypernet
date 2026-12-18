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

The prompts below are **not written yet**.  JXP answers the Q&A first; Setup
#0 then turns the proposed list into numbered prompts.

## Conventions

Carried over from `wiggles_l1a_prompts.md`, with the changes marked.

- `ocean14`.  Run via `conda run -n ocean14 python ...`.
- **Model (changed).**  Fable (`claude-fable-5-2`), also for subagents.
- **JXP runs git.**  Claude runs no state-changing git command.
- Run scripts **from the repository root**: `python -m hypernet.wiggles.<name>`.
- `pytest -q` after each step.  **247 passed on 2026-12-16.**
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
   opens a new question.  Then write the numbered prompts of this section from
   the proposed tasks, in the order JXP chose, leaving out what was declined.
   Do not edit the note yet.  Log your work.

## Q&A

### At the onset -- 2026-12-17 (Fable)

1. **In what form did Kevin read the note?**  He recommends putting the formula
   in the report "as a mathematical equation", but §4 has it.  If he read the
   raw Markdown, he saw LaTeX source there and for ρw in §1.  *Default: I add
   the formula in his notation next to eq. 14-15 either way, and the next
   version goes to him as a PDF with rendered equations.  Tell me how you made
   the first one, if you did.*
>A.

2. **Which new analyses do we take on?**  Tasks C to F above are new work.
   C, D and the lab figure answer direct questions.  E and F are larger and
   could change what §6.5 and Appendix A say.
   *Default: C, D, the lab figure and E now.  F as a rough estimate only: if
   it comes out far below what is left after the correction, one sentence; if
   it is comparable, I stop and ask.*
>A.

3. **Keep the draft Kevin read?**  His comments refer to its section and figure
   numbers, which will shift.  *Default: copy it to
   `reports/wiggles_technical_note_2026-12-16.md`, frozen, and edit the
   original.  New sections go where they do not renumber the old figures if
   that is possible.*
>A.

4. **How far does Kevin's terminology go (comment 4)?**  "Central wavelength"
   and "SRF width" in place of "pixel grid" and "response function".
   *Default: the note, its figures and `docs/wiggles_interpolate.md`.  Not the
   code, the docstrings or the column names of committed tables.*
>A.

5. **The name of the metric (comment 5).**  The second difference already uses
   a fixed ± 1 nm in wavelength, so it does not depend on the pixel spacing.
   *Default: keep "line excess", define it once in full with its two lengths
   (± 1 nm step, ± 5 nm window), write "line excess (1 nm, ± 5 nm)" in table
   headers, and add the sensitivity table of task D.*  The alternative is a new
   short name of your or Kevin's choice.
>A.

6. **May the lab line profiles be shown (comment 8)?**  They are Joel's lamp
   spectra.  The derived tables are already in the public repository, but no
   lab spectrum is.  *Default: the figure goes into `reports/figs/note/` like
   the others, I may open it, and the reply asks Joel whether he objects.*
>A.

7. **Figure 2 as a publication of its own (comment 7).**  *Default: not part of
   this revision.  The reply thanks Kevin and says you will come back to it.
   §3 is not expanded for it.*
>A.

8. **Wait for the detailed review?**  Kevin offers one later.  *Default: go
   ahead now and send a second draft; his detailed review is then of that
   draft.*
>A.

9. **The reply.**  *Default: one plain-text reply to Kevin (copy Joel) in
   `correspondence/`, answering his eleven points in his order and ending with
   the summary he asks for, written last.  The note carries the detail.*
>A.

10. **Authorship.**  The note still says "[Authors and affiliations to be
    agreed]".  *Default: leave it.*
>A.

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
