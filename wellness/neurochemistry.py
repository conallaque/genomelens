# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Neurochemistry — dopamine, serotonin, plasticity, stress & reward profile
==========================================================================

A dedicated deep-genetics module for the brain's monoamine systems, packaging
the well-established "warrior vs worrier" COMT literature with matching MAOA,
BDNF, DRD2/DRD4, 5-HTT, HTR2A, CACNA1C, OPRM1, TPH2, and CHRNA5 findings into
a *composite phenotype* with concrete practical recommendations (caffeine
protocol, stimulant / SSRI response prediction, meditation style fit, career
neurotype signature, addiction-risk red flags).

Every claim is grounded in the published literature — coefficients from primary
papers where meaningful (e.g. COMT Val158Met increases enzyme activity ~3-4×;
BDNF Val66Met reduces activity-dependent secretion by ~30%).

Coverage
--------
  • **Prefrontal dopamine tone** — COMT Val158Met (rs4680) + rs4633 (LD tag).
  • **Whole-brain monoamine turnover** — MAOA rs6323 (X-linked; high vs low
    activity — the *high* variant is the healthier one; low-activity MAOA
    plus adverse childhood = increased aggression risk in Caspi 2002).
  • **Neuroplasticity** — BDNF Val66Met (rs6265). Met carriers have ~30% less
    activity-dependent BDNF secretion, reduced motor learning, slower stroke
    recovery, worse working-memory training gains.
  • **Reward / dopamine-receptor density** — DRD2/ANKK1 Taq1A (rs1800497),
    DRD4 -521 (rs1800955), OPRM1 A118G (rs1799971).
  • **Serotonin signaling** — 5-HTTLPR (proxy rs25531), HTR2A T102C (rs6313),
    TPH2 rs4570625.
  • **Mood stability / calcium channels** — CACNA1C rs1006737 (the strongest
    common bipolar / SCZ / MDD locus).
  • **Nicotine receptor / addiction risk** — CHRNA5 rs16969968 (heavy-smoker
    variant; also raises lung-cancer risk).

Composite output
----------------
Categorized findings + a `composite` block with predicted:
  • Stress-response profile ("warrior", "worrier", "adaptive middle").
  • Learning / plasticity tier.
  • Stimulant response prediction (Val/Met + Val/Val → higher expected effect).
  • SSRI response prediction (COMT × 5-HTTLPR × MAOA activity).
  • Caffeine protocol (dose ceiling, cut-off time — cross-references CYP1A2 if present).
  • Meditation-style fit (focused-attention vs open-monitoring vs somatic).
  • Career neurotype signature.
  • Addiction / substance-use flags.

References
----------
Egan 2001 PNAS (COMT & prefrontal function); Diamond 2007 (Val/Met heterozygote
advantage on cognition). Meyer-Lindenberg 2006 Neuron (MAOA X sociocognition).
Egan 2003 Cell (BDNF Val66Met & memory / hippocampal function). Chen 2006 Science
(BDNF Val66Met knock-in mouse). Caspi 2002 Science (MAOA × childhood adversity).
Ge 2009 (IL28B - not here). Way & Taylor 2010 (COMT & social pain). Wang 2019
(CACNA1C & psychiatric spectrum). Bertelsen 2015 (CHRNA5 & lung cancer).
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import pandas as pd

from wellness.neurochemistry_research import research_inferences

if TYPE_CHECKING:
    from wellness.contracts import NeurochemistryResult

logger = logging.getLogger(__name__)

CAT_DOPAMINE = "Prefrontal Dopamine (COMT axis)"
CAT_MONOAMINE = "Monoamine Turnover (MAOA)"
CAT_PLASTICITY = "Neuroplasticity (BDNF)"
CAT_REWARD = "Reward & Receptor Density"
CAT_SEROTONIN = "Serotonin System"
CAT_MOOD = "Mood Stability & Ion Channels"
CAT_ADDICTION = "Addiction / Substance Response"


def _gt(df, rsid: str) -> str | None:
    """Allele string for `rsid`, block-aware.

    WHY THIS CHANGED. This read the raw `genotype` column, which a
    block-compressed WGS callset leaves empty at every homozygous-reference
    locus -- the caller emitted a reference block instead of a row per site.
    Every such locus therefore returned None and the whole module reported
    "Not typed" for a genome that had in fact been sequenced to full depth
    across all twelve loci it reads.

    `resolve_locus` reads the reference block and synthesizes the allele
    string from the CANONICAL GRCh38 reference base, so the answer is the same
    whether the genome was spelled out by an array or compressed by a caller.
    """
    from core.locus_resolution import resolve_locus
    if df is None:
        return None
    # NO `rsid in index` GUARD: on a variant-only WGS VCF a hom-reference
    # locus has no row, and only the resolver may say whether a callable
    # region mask or reference block establishes it.
    if rsid in df.index and df.index.duplicated().any():
        df = df[~df.index.duplicated(keep="first")]
    g = resolve_locus(df, rsid).genotype
    if not g:
        return None
    return str(g).upper().replace(" ", "").replace("-", "") or None


def _is_reference_genotype(rsid: str, gt: str | None) -> bool:
    """Whether this genotype is simply the GRCh38 reference at both copies.

    Needed because several loci here are oriented so that the REFERENCE base
    is the one the module counts: rs1800955 counts T and GRCh38 REF is T,
    rs6323 treats G as low-activity and GRCh38 REF is G. Before the accessor
    resolved reference blocks those loci were usually absent and quietly
    produced nothing; resolving them correctly means the reference genotype
    now arrives at every branch, and a reference genotype presented as a
    distinguishing phenotype is a finding about the reference, not about the
    person.
    """
    from core.rsid_coordinates import lookup
    coord = lookup(rsid)
    if coord is None or not coord.ref or len(coord.ref) != 1 or not gt:
        return False
    return set(gt) == {coord.ref.upper()}


def _find(category, name, gene, rsid, genotype, phenotype, mechanism, action,
          confidence, citation, impact="informative"):
    """One neurochemistry call.

    ``impact`` exists because the economics layer reads it. It was reading a key
    this function never emitted, so ``finding.get("impact")`` was always None,
    the "skip neutral calls" guard never fired, and a wild-type genotype with
    action "None specific." was priced at the gene's full economic value —
    $43,000 across DRD2 and OPRM1 for a person typical at both.

    The discriminator is NOT "does this branch have advice in it". COMT Val/Met
    and BDNF Val/Val both carry a real phenotype and a real action, and both are
    still "neutral": the test is whether the genotype changes *the intervention
    the economics entry prices*. COMT prices catecholamine-clearance-guided
    SSRI/SNRI selection, so the intermediate-clearance heterozygote is the
    reference; BDNF prices exercise-first therapy selection, which exists for
    reduced-secretion Met carriers, so full-secretion Val/Val is the reference.
    Reference genotype → "neutral"; anything that moves the intervention →
    "informative". `impact` gates the economics only: a "neutral" finding still
    appears in the neurochemistry report with its phenotype and action intact.

    Any branch that leaves this defaulted is opting out of the guard silently,
    which is how COMT and BDNF stayed priced for a whole extra fix cycle.
    """
    return {
        "category": category, "name": name, "gene": gene, "rsid": rsid,
        "genotype": genotype or "—", "phenotype": phenotype,
        "mechanism": mechanism, "action": action,
        "confidence": confidence, "citation": citation,
        "impact": impact,
    }


# ── COMT — the warrior/worrier axis ───────────────────────────────────────────

def _comt(df):
    gt = _gt(df, "rs4680")
    if gt is None:
        return None
    # G = Val (fast enzyme, ~3-4× activity); A = Met (slow enzyme)
    n_val = gt.count("G")
    impact = "informative"
    if n_val == 2:
        ph = ("Warrior (Val/Val) — fast prefrontal dopamine clearance")
        mech = ("Homozygous Val158Met = ~3-4× COMT enzyme activity in the "
                "prefrontal cortex. Lower baseline PFC dopamine, but strong "
                "stress resilience and preserved cognition under acute pressure. "
                "Reward system needs stimulation gradients; risk-tolerant; "
                "often lower anxiety trait but higher sensation-seeking.")
        action = ("Thrives under moderate/high pressure; can find low-arousal "
                  "environments unbearable. Prefer variable-intensity work. "
                  "Stimulants (caffeine, methylphenidate, amphetamine) tend to "
                  "have stronger cognitive effects than in Met/Met carriers.")
    elif n_val == 0:
        ph = "Worrier (Met/Met) — slow prefrontal dopamine clearance"
        mech = ("Homozygous Met/Met COMT clears prefrontal dopamine much more "
                "slowly. Higher baseline PFC dopamine → better sustained "
                "working memory when calm, but dopamine 'overload' under acute "
                "stress → anxiety, choking under pressure, rumination. Better "
                "pain thresholds; often more emotionally reactive.")
        action = ("Structure high-stakes cognitive work for calm environments. "
                  "Stress-management practices materially improve performance. "
                  "Stimulants may over-shoot — small doses often work better than large.")
    else:
        ph = "Adaptive middle (Val/Met) — heterozygote advantage on cognition"
        mech = ("Heterozygous Val/Met is the most common European genotype "
                "(~50%). On average, Val/Met carriers score BETTER on complex "
                "cognitive tasks under moderate stress than either homozygote "
                "(documented heterozygote advantage; Diamond 2007). You retain "
                "some Warrior stress-resilience AND some Worrier working-memory "
                "sustainment.")
        action = ("Genuinely favorable for high-performance / high-pressure "
                  "cognitive work. Handles acute stress well without paying the "
                  "sustained-cognition tax of Val/Val.")
        # NOTE: COMT's reference genotype is the HETEROZYGOTE, not a homozygote.
        # Val/Met is the population mode (~50%) with intermediate clearance, so
        # there is no COMT-guided SSRI/SNRI dose adjustment to price here; both
        # homozygotes are the informative extremes. This branch still carries a
        # phenotype and an action for the report — `impact` gates the economics
        # only. Do not "correct" this to n_val == 2.
        impact = "neutral"
    return _find(CAT_DOPAMINE, "COMT Val158Met", "COMT", "rs4680", gt, ph,
                 mech, action, "high",
                 "Egan 2001 PNAS; Diamond 2007; Meyer-Lindenberg 2006",
                 impact=impact)


# ── MAOA — X-linked monoamine turnover ────────────────────────────────────────

def _maoa(df):
    gt = _gt(df, "rs6323")
    if gt is None:
        return None
    # T = high-activity (T-allele-carrying males have MAOA-H phenotype)
    if "T" in gt and "G" not in gt:
        ph = "MAOA-H (high activity) — fast monoamine clearance"
        mech = ("The high-activity MAOA allele produces more enzyme, "
                "meaning faster intracellular breakdown of serotonin, "
                "norepinephrine, and dopamine. Emotional intensity clears "
                "faster, less rumination, better stress recovery.")
        action = ("Rapid affective recovery — negative emotions don't linger "
                  "as long as they do for MAOA-L carriers. Modest reduction "
                  "in SSRI headroom (you already clear serotonin fast). "
                  "Modestly protective against depression's rumination subtype.")
        conf = "low"
    elif "G" in gt and "T" not in gt:
        ph = "MAOA-L (low activity) — slow monoamine clearance"
        mech = ("Low-activity MAOA leaves more serotonin/norepinephrine/dopamine "
                "in the synapse. Caspi 2002 famously showed that MAOA-L "
                "combined with childhood adversity substantially raises "
                "impulsive-aggression risk. In the absence of severe adversity, "
                "MAOA-L is largely neutral or mildly enhances emotional depth.")
        action = ("Awareness only; the Caspi × environment interaction requires "
                  "severe childhood adversity to become behaviorally relevant. "
                  "Meditation and emotion-regulation practices are especially "
                  "valuable.")
        conf = "low"
    else:
        ph = "MAOA heterozygous (female carrier / mixed activity)"
        mech = ("Females are heterozygous at this X-linked locus and show "
                "intermediate MAOA activity due to random X-inactivation.")
        action = "Awareness only; intermediate turnover phenotype."
        conf = "low"
    # The activity class is defined by the promoter repeat (uVNTR), not by this SNP: rs6323 is a partial stand-in, so the grade is low by evidence, not by effect size.
    mech += (" Evidence grade: low. The activity class is defined by the promoter repeat (MAOA-uVNTR: 3.5 or 4 copies high, 3 or 5 low), and rs6323 only tags it; "
             "where an alignment is attached the repeat is estimated from read pairs in the read-level section.")
    return _find(CAT_MONOAMINE, "MAOA activity level", "MAOA", "rs6323", gt,
                 ph, mech, action, conf,
                 "Sabol 1998 (PMID 9799080); Caspi 2002 Science; Meyer-Lindenberg 2006 Neuron")


# ── BDNF — plasticity ────────────────────────────────────────────────────────

def _bdnf(df):
    gt = _gt(df, "rs6265")
    if gt is None:
        return None
    n_T = gt.count("T")   # T = Met allele; C = Val (favorable)
    impact = "informative"
    if n_T == 0:
        ph = "BDNF Val/Val — full activity-dependent BDNF secretion"
        mech = ("Both alleles encode the Val66 form of pro-BDNF, which is "
                "efficiently trafficked and released in response to neural "
                "activity. Better motor learning, better working-memory "
                "training gains, better recovery from stroke, better long-term "
                "expertise accrual through deliberate practice.")
        action = ("Genuinely favorable for skill acquisition. Time invested in "
                  "deliberate practice pays off more than average — spend the "
                  "reps in the domains you care about.")
        # Full activity-dependent secretion is the reference: the econ entry
        # prices exercise-first / BDNF-aware therapy selection, which exists for
        # reduced-secretion Met carriers. Nothing to adjust for Val/Val.
        impact = "neutral"
        conf = "high"
    elif n_T == 1:
        ph = "BDNF Val/Met heterozygous — modestly reduced activity-dependent secretion"
        mech = ("Met66 pro-BDNF is trafficked less efficiently to dendrites; "
                "activity-dependent BDNF secretion is reduced ~30% per Met "
                "allele. Modestly slower complex-motor and working-memory "
                "training gains than Val/Val.")
        action = ("Emphasize consistent practice over intense bursts; aerobic "
                  "exercise materially raises baseline BDNF and partly "
                  "compensates.")
        conf = "high"
    else:
        ph = "BDNF Met/Met — reduced activity-dependent secretion"
        mech = ("Met/Met carriers have ~50% reduced activity-dependent BDNF "
                "secretion. Documented differences in hippocampal function, "
                "motor-learning speed, and recovery from stroke.")
        action = ("Aerobic exercise (running, cycling, swimming) is the single "
                  "most effective non-pharmacological BDNF booster and largely "
                  "closes the gap. Prioritize consistent moderate-intensity "
                  "cardio over occasional intense sessions.")
        conf = "high"
    return _find(CAT_PLASTICITY, "BDNF Val66Met", "BDNF", "rs6265", gt,
                 ph, mech, action, conf,
                 "Egan 2003 Cell; Chen 2006 Science",
                 impact=impact)


# ── DRD2/ANKK1 Taq1A ─────────────────────────────────────────────────────────

def _drd2(df):
    gt = _gt(df, "rs1800497")
    if gt is None:
        return None
    impact = "informative"
    # PLUS strand: A = A1 allele (E713K; fewer D2 receptors); G = A2 (normal)
    n_T = gt.count("A")
    if n_T >= 1:
        ph = f"DRD2/ANKK1 Taq1A A1 carrier ({n_T}× A) — reduced striatal D2 density"
        mech = ("The Taq1A A1 allele associates with ~30% lower striatal D2 "
                "receptor density. Reduced reward-sensitivity feedback: more "
                "prone to reward-deficiency behaviors (higher addiction-"
                "susceptibility signal), and modestly attenuated aversive-"
                "learning from punishment.")
        action = ("Awareness. Reward-deficiency susceptibility is real but not "
                  "deterministic — behaviors matter more. Regular reward from "
                  "physical activity and creative work partly compensates.")
        conf = "moderate"
    else:
        ph = "DRD2/ANKK1 Taq1A A2/A2 — typical striatal D2 receptor density"
        mech = "Standard dopamine receptor density and reward-sensitivity."
        action = "None specific."
        impact = "neutral"   # typical result, nothing to act on
        conf = "moderate"
    return _find(CAT_REWARD, "DRD2 / ANKK1 Taq1A", "DRD2/ANKK1", "rs1800497",
                 gt, ph, mech, action, conf,
                 "Blum 1990 JAMA; Neville 2004",
                 impact=impact)


# ── DRD4 -521 ────────────────────────────────────────────────────────────────

def _drd4(df):
    gt = _gt(df, "rs1800955")
    if gt is None:
        return None
    n_T = gt.count("T")
    if n_T == 2:
        ph = "DRD4 -521 T/T — higher promoter activity"
        mech = "Higher DRD4 expression; some link to novelty-seeking and ADHD subphenotypes."
        conf = "moderate"
    elif n_T == 1:
        ph = "DRD4 -521 T/C — intermediate DRD4 expression"
        mech = "Intermediate DRD4 promoter activity."
        conf = "moderate"
    else:
        ph = "DRD4 -521 C/C — lower promoter activity"
        mech = "Lower DRD4 expression."
        conf = "moderate"
    return _find(CAT_REWARD, "DRD4 -521 promoter", "DRD4", "rs1800955", gt,
                 ph, mech, "Novelty-seeking is behavioral, not fixed by this variant.",
                 conf, "Okuyama 2000")


# ── OPRM1 A118G — mu-opioid receptor / reward sensitivity ─────────────────────

def _oprm1(df):
    gt = _gt(df, "rs1799971")
    if gt is None:
        return None
    impact = "informative"
    n_G = gt.count("G")
    if n_G >= 1:
        ph = f"OPRM1 A118G G-carrier ({n_G}× G) — altered opioid receptor affinity"
        mech = ("The G118 allele produces a mu-opioid receptor with higher "
                "affinity for beta-endorphin. Documented effects: enhanced "
                "response to social bonding cues (Way & Taylor 2010), altered "
                "opioid analgesic dose requirements (G-carriers often need "
                "higher morphine doses post-op), and different alcohol-reward "
                "signaling. Naltrexone response is stronger in G-carriers "
                "(a key predictor for alcohol-use-disorder treatment).")
        action = ("Flag OPRM1 status if being prescribed post-surgical opioids "
                  "(may need dose adjustment) or if ever discussing naltrexone "
                  "for alcohol reduction (strong predicted response).")
        conf = "high"
    else:
        ph = "OPRM1 A118G A/A — standard mu-opioid receptor"
        mech = "Standard opioid receptor kinetics."
        action = "None specific."
        impact = "neutral"   # typical result, nothing to act on
        conf = "high"
    return _find(CAT_REWARD, "OPRM1 A118G (mu-opioid receptor)", "OPRM1",
                 "rs1799971", gt, ph, mech, action, conf,
                 "Bond 1998; Way & Taylor 2010; Anton 2008 (naltrexone)",
                 impact=impact)


# ── 5-HTTLPR proxy ────────────────────────────────────────────────────────────

def _five_htt(df):
    gt = _gt(df, "rs25531")
    if gt is None:
        return None
    return _find(CAT_SEROTONIN, "5-HTTLPR proxy (rs25531)", "SLC6A4",
                 "rs25531", gt,
                 "5-HTT expression variant",
                 "rs25531 is a partial proxy for the 5-HTTLPR VNTR (which is "
                 "not on consumer chips). The LA/LG/S polymorphism shifts "
                 "serotonin transporter expression and has weak, replication-"
                 "inconsistent associations with depression susceptibility × "
                 "life stress.",
                 "Effect sizes are small and controversial — do not over-read.",
                 "low", "Hariri 2002; Caspi 2003; meta-analysis debate")


# ── HTR2A T102C ──────────────────────────────────────────────────────────────

def _htr2a(df):
    gt = _gt(df, "rs6313")
    if gt is None:
        return None
    return _find(CAT_SEROTONIN, "HTR2A T102C", "HTR2A", "rs6313", gt,
                 f"HTR2A rs6313 {gt}",
                 "5-HT2A receptor coding-region SNP. Associations with SSRI "
                 "response (STAR*D showed T-carriers respond slightly worse), "
                 "PTSD susceptibility, and personality traits are replicated "
                 "but modest.",
                 "Small effect. Not action-guiding on its own.",
                 "low", "McMahon 2006 (STAR*D)")


# ── TPH2 ─────────────────────────────────────────────────────────────────────

def _tph2(df):
    gt = _gt(df, "rs4570625")
    if gt is None:
        return None
    return _find(CAT_SEROTONIN, "TPH2 -703G/T", "TPH2", "rs4570625", gt,
                 f"TPH2 rs4570625 {gt}",
                 "TPH2 rate-limits brain serotonin synthesis. rs4570625 T-"
                 "carriers have modestly altered brain 5-HT levels and some "
                 "reported associations with anxiety and treatment response.",
                 "Small effect; not action-guiding on its own.",
                 "low", "Tsai 2009; multiple candidate-gene studies")


# ── CACNA1C — mood stability ─────────────────────────────────────────────────

def _cacna1c(df):
    gt = _gt(df, "rs1006737")
    if gt is None:
        return None
    impact = "informative"
    n_A = gt.count("A")
    if n_A >= 1:
        ph = f"CACNA1C rs1006737 A-carrier ({n_A}× A) — common cross-psychiatric variant"
        mech = ("rs1006737-A is a well-replicated common variant associated at the "
                "POPULATION level with bipolar disorder, schizophrenia, and major "
                "depression (OR ~1.15-1.3 per allele). Crucially, that is a tiny "
                "per-individual effect: the allele is carried by ~30-40% of "
                "healthy people, and on its own it shifts your personal risk "
                "negligibly. It is not predictive or diagnostic for any single "
                "person — only a faint tile in a highly polygenic picture.")
        action = ("No action beyond general mental-wellness basics (sleep, "
                  "circadian consistency, stress management). This variant is "
                  "NOT a reason for concern about any psychiatric condition.")
        # Low confidence at the INDIVIDUAL level: a single OR~1.2 common variant
        # carries essentially no predictive power for a person (see user note).
        conf = "low"
    else:
        ph = "CACNA1C rs1006737 G/G — reference genotype"
        mech = "Standard L-type calcium channel expression."
        action = "None specific."
        impact = "neutral"   # typical result, nothing to act on
        conf = "low"
    return _find(CAT_MOOD, "CACNA1C rs1006737 (cross-psychiatric)",
                 "CACNA1C", "rs1006737", gt, ph, mech, action, conf,
                 "PGC 2011 & 2013; Green 2013",
                 impact=impact)


# ── CHRNA5 — nicotine addiction / lung cancer ─────────────────────────────────

def _chrna5(df):
    gt = _gt(df, "rs16969968")
    if gt is None:
        return None
    impact = "informative"
    n_A = gt.count("A")
    if n_A >= 1:
        ph = f"CHRNA5 rs16969968 A-carrier ({n_A}× A) — heavy-smoker + lung-cancer risk allele"
        mech = ("rs16969968 A allele encodes a partial-loss-of-function α5 "
                "nicotinic acetylcholine receptor. Carriers who ever smoke tend "
                "to smoke MORE per day (need more nicotine for the same "
                "receptor stimulation) and have materially higher lung-cancer "
                "and COPD risk if they do. Zero risk if never a smoker.")
        action = ("**The clearest gene-behavior prevention lever in your "
                  "genome:** never start smoking or vaping. If you already "
                  "smoke, this variant makes quitting harder AND makes "
                  "continued smoking more dangerous — varenicline/bupropion + "
                  "counseling are more effective in carriers.")
        conf = "high"
    else:
        ph = "CHRNA5 rs16969968 G/G — standard α5 nAChR"
        mech = "Standard α5 nicotinic acetylcholine receptor function."
        action = "None specific."
        impact = "neutral"   # typical result, nothing to act on
        conf = "high"
    return _find(CAT_ADDICTION, "CHRNA5 nicotine dependence + lung cancer",
                 "CHRNA5", "rs16969968", gt, ph, mech, action, conf,
                 "Thorgeirsson 2008 Nature; Bertelsen 2015",
                 impact=impact)


# ══════════════════════════════════════════════════════════════════════════
# Composite phenotype synthesis
# ══════════════════════════════════════════════════════════════════════════

def _classify_comt(gt: str | None) -> str:
    if not gt:
        return "unknown"
    n_val = gt.count("G")
    return {2: "warrior", 1: "middle", 0: "worrier"}.get(n_val, "unknown")


def _classify_maoa(gt: str | None) -> str:
    if not gt:
        return "unknown"
    if "T" in gt and "G" not in gt:
        return "MAOA-H"
    if "G" in gt and "T" not in gt:
        return "MAOA-L"
    return "heterozygous"


def _classify_bdnf(gt: str | None) -> str:
    if not gt:
        return "unknown"
    n_T = gt.count("T")
    return {0: "Val/Val (full)", 1: "Val/Met (reduced)",
            2: "Met/Met (low)"}.get(n_T, "unknown")


def build_composite(df: pd.DataFrame, findings: list[dict]) -> dict:
    """Assemble the practical composite phenotype and recommendations."""
    comt = _classify_comt(_gt(df, "rs4680"))
    maoa = _classify_maoa(_gt(df, "rs6323"))
    bdnf = _classify_bdnf(_gt(df, "rs6265"))
    oprm1 = _gt(df, "rs1799971")
    chrna5 = _gt(df, "rs16969968")

    # ── Stress response profile ────
    if comt == "warrior" and maoa == "MAOA-H":
        stress_profile = ("Warrior + MAOA-H — fastest overall monoamine turnover. "
                          "Strong stress resilience; rapid emotional recovery; "
                          "needs stimulation gradients to feel engaged.")
    elif comt == "worrier" and maoa == "MAOA-L":
        stress_profile = ("Worrier + MAOA-L — slowest monoamine turnover. "
                          "Sustained cognitive depth but prone to rumination "
                          "and acute-stress overload. Emotion-regulation "
                          "practices are especially valuable.")
    elif comt == "middle" and maoa == "MAOA-H":
        stress_profile = ("Val/Met COMT with high-activity MAOA. Both are "
                          "common genotypes, not a ranking.")
    elif comt == "middle":
        stress_profile = ("Val/Met COMT — the most common genotype at this "
                          "locus in European-ancestry populations.")
    else:
        stress_profile = f"{comt.title()} x {maoa} - see individual entries."

    # ── Plasticity tier ────
    plasticity_tier = {
        "Val/Val (full)": "Full-secretion BDNF genotype (the common one).",
        "Val/Met (reduced)": "One reduced-secretion Met allele.",
        "Met/Met (low)": "Two reduced-secretion Met alleles.",
        "unknown": "Not determined from the loci this module reads.",
    }[bdnf]

    # ── WHAT THIS MODULE WILL NOT SAY ──────────────────────────────────────
    #
    # The previous version of this function emitted stimulant and SSRI
    # response predictions, per-dose caffeine ceilings in milligrams, and
    # named career recommendations ("suits: entrepreneurship, surgery/ER
    # medicine, tactical/military ...") derived from two or three common
    # variants. None of that is supportable.
    #
    # COMT Val158Met, BDNF Val66Met and MAOA-uVNTR are common polymorphisms
    # with small average effects measured across groups. An effect that is
    # real at the population level and a fraction of a standard deviation in
    # size does not identify which drug a person should take, what dose, what
    # job they should hold, or which meditation style suits them. Presenting
    # it that way converts a weak group-level association into a specific
    # individual instruction, which is the single most misleading thing a
    # consumer genomics report can do -- and it did it for medication.
    #
    # What survives: the genotype, the enzyme-level mechanism it is named for,
    # and an explicit statement of what cannot be concluded.

    _UNSUPPORTED = (
        "Not reported. Common variants at these loci have small average "
        "effects measured between groups; they do not predict an individual's "
        "response to a medication, a dose, or a stimulant, and this module "
        "will not generate one. Medication decisions belong with a prescriber "
        "and, where a validated pharmacogenomic marker exists, with the "
        "pharmacogenomics section rather than this one.")

    stimulant_response = _UNSUPPORTED
    ssri = _UNSUPPORTED
    caffeine = ("Not reported. No per-dose caffeine ceiling is derivable from "
                "these loci; CYP1A2 is the caffeine-metabolism gene and is "
                "reported separately where genotyped.")
    meditation = ("Not reported. No locus here has been shown to predict which "
                  "contemplative practice suits a person.")
    career = ("Not reported. This module makes no occupational inference. "
              "Common neurotransmitter-pathway variants have small average "
              "effects and no established predictive value for occupational "
              "fit or performance, and presenting them as career guidance "
              "would misrepresent the size of the evidence.")

    # ── Addiction / substance risk flags ────
    #
    # These are retained because each names a SPECIFIC, well-replicated
    # association with a clear behavioral implication -- and each is phrased
    # as information rather than instruction.
    substance_flags = []
    if chrna5 and "A" in chrna5:
        substance_flags.append(
            "CHRNA5 A-allele carrier: among people who smoke, A-carriers show "
            "higher nicotine dependence and higher lung-cancer risk. This "
            "affects the consequences of smoking; it says nothing about "
            "whether a person will start.")
    if oprm1 and "G" in oprm1:
        substance_flags.append(
            "OPRM1 118G carrier: associated in some studies with altered "
            "opioid analgesic requirements and with naltrexone response in "
            "alcohol-use disorder. Evidence is mixed and this is not a "
            "prescribing recommendation; raise it with a clinician rather "
            "than acting on it.")
    if comt == "warrior":
        substance_flags.append(
            "COMT Val/Val: studied in relation to reward sensitivity. The "
            "reported effects are small and group-level, and this is not a "
            "prediction about any individual's substance use.")

    return {
        "comt_class": comt,
        "maoa_class": maoa,
        "bdnf_class": bdnf,
        "stress_response_profile": stress_profile,
        "plasticity_tier": plasticity_tier,
        "stimulant_response": stimulant_response,
        "ssri_response": ssri,
        "caffeine_protocol": caffeine,
        # CYP1A2 rs762551, block-aware, for the cross-panel coffee insight (`wellness.holistic_synthesis`); None if
        # untyped. This module derives nothing from it.
        "cyp1a2_rs762551": _gt(df, "rs762551"),
        "meditation_fit": meditation,
        "career_neurotype": career,
        "substance_flags": substance_flags,
        # RC7c2: labeled published inferences with cited effect sizes and replication status (wellness/neurochemistry_research.py); in no total
        "research_inferences": research_inferences(df, _gt),
        "clinical_significance": (
            "UNKNOWN — common-variant associations only. Nothing in this "
            "section establishes a diagnosis, a medication choice, or a dose."),
        "effect_size_caveat": (
            "Every locus here is a common polymorphism with a small average "
            "effect measured between groups. Group-level differences of this "
            "size do not identify what is true of one person."),
    }


# ══════════════════════════════════════════════════════════════════════════
# Master analyzer
# ══════════════════════════════════════════════════════════════════════════

CATEGORY_ORDER = [CAT_DOPAMINE, CAT_MONOAMINE, CAT_PLASTICITY, CAT_REWARD,
                  CAT_SEROTONIN, CAT_MOOD, CAT_ADDICTION]


def analyze_neurochemistry(df: pd.DataFrame) -> NeurochemistryResult:
    """Full neurochemistry work-up + composite phenotype recommendations."""
    analyzers = [_comt, _maoa, _bdnf, _drd2, _drd4, _oprm1,
                 _five_htt, _htr2a, _tph2, _cacna1c, _chrna5]
    findings: list[dict] = []
    for a in analyzers:
        try:
            r = a(df)
        except Exception as exc:
            logger.warning("the neurochemistry analyzer %s failed (%s: %s); "
                           "its finding is left out", getattr(a, "__name__", a), type(exc).__name__, exc)
            continue
        if r is None:
            continue
        findings.append(r)

    by_category: dict[str, list[dict]] = {}
    for f in findings:
        by_category.setdefault(f["category"], []).append(f)

    composite = build_composite(df, findings)

    return {
        "available": bool(findings),
        "n_findings": len(findings),
        "findings": findings,
        "by_category": by_category,
        "categories": [c for c in CATEGORY_ORDER if c in by_category],
        "composite": composite,
    }
