"""Expected results of the discrete event simulation (DES) of the biotinidase example, computed by numerical integration.

The values of source "hand" of the DES in expected-results.json come from this script. It reads the parameters of the models from
vallejotorres2015-biotinidase.ttl and integrates the semantics of the DES of JaDES, without simulating:

- Continuous discount of 3 %: a payoff at t is worth 1.03^-t, and an annual payoff between a and b, (1.03^-a - 1.03^-b) / ln(1.03).
- A lifetime probability p within a window of width W is a constant hazard -ln(1 - p) / W. The windows are [0, 1) for the acute symptoms and the
  death, and [1, 2) for the chronic symptoms (W = 1). The death of the infant stops everything; the acute symptoms end at 1 year of age.
- The death at the life expectancy (82.272854 years, 9.6 less with a cognitive deficit) is rounded to days, as in the simulation.
- The utility is the base one minus the largest disutility present.
- With screening, every case is detected at time 0 (sensitivity 1) and has no symptoms (the effect of the early detection in the article; the
  biotin started at the diagnosis in the knowledge model). The newborns without the disease are those of the superpatient (ADR-025): the first test,
  and the retest and the confirmation of the false positives.
- Without screening, a profound case is diagnosed at its first symptom, and treated and followed up from then on. In the article, it follows the whole
  natural history; in the knowledge model, the biotin prevents the symptoms and the death that have not happened yet. A partial case has no symptoms
  in the article, so it is never diagnosed.

Run it with Python 3, from this folder: python des_expected_values.py
"""
import math
import re

with open('vallejotorres2015-biotinidase.ttl', encoding='utf-8') as f:
    ONTOLOGY = f.read()


def value(name):
    """The expected value of a parameter of the ontology"""
    block = re.search(r'^osdi:' + name + r' rdf:type.*?(?=\n###|\Z)', ONTOLOGY, re.M | re.S).group(0)
    return float(re.search(r'hasExpectedValue "([^"]+)"', block).group(1))


L3 = math.log(1.03)


def v(t):
    return 1.03 ** -t


def annual(a, b):
    """An annual payoff of 1 between a and b, with continuous discount"""
    return (v(a) - v(b)) / L3 if b > a else 0.0


def simpson(f, a, b, n=2000):
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += f(a + i * h) * (4 if i % 2 else 2)
    return s * h / 3


def hazard(p):
    return -math.log(1 - p)


# Population and disease
U = value('BD_PopulationUtility')
L = round(value('BD_PopulationLifeExpectancy') * 365) / 365
LC = round((value('BD_PopulationLifeExpectancy') - value('BD_CognitiveDeficitLifeExpectancyReductionMagnitude')) * 365) / 365
PREVALENCE = value('BD_BirthPrevalence')
PROFOUND = value('BD_ProfoundProportion')
# Costs
TEST = value('BD_ScreeningTestCost')
BLOOD = value('BD_BloodExtractionCost')
CONFIRMATION = TEST + BLOOD + value('BD_EnzymaticDeterminationCost') + value('BD_MutationAnalysisCost')
DIAGNOSIS = CONFIRMATION + value('BD_OrganicAcidsCost') + value('BD_AcylcarnitinesCost')      # the diagnostic tests and the follow-up at the diagnosis
SV, AU, VA = value('BD_SpecialistVisitCost'), value('BD_AudiometryCost'), value('BD_VisualAcuityTestCost')
EVALUATION = value('BD_OrganicAcidsCost') + value('BD_AcylcarnitinesCost') + SV + AU + VA
TABLET = value('BD_BiotinTabletCost')
MANAGEMENT_PROFOUND = 2 * 8760 / 24 * TABLET + EVALUATION                                         # 2 tablets a day and an annual evaluation
MANAGEMENT_PARTIAL = 8760 / 168 * TABLET + EVALUATION / 2                                         # 1 tablet a week and a biennial evaluation
HOSPITALIZATION = value('BD_HospitalizationCost')
ICU = value('BD_IntensiveCareDeathCost')
SP = value('BD_SpeechTherapistVisitCost')
COGNITIVE_ONCE = SV + value('BD_ElectroencephalographyCost') + value('BD_MRICost') + value('BD_KaryotypeCost') + value('BD_GenomicHybridizationCost')
COGNITIVE_ANNUAL = 2 * SV + SP
HEARING_ONCE = SV + AU + value('BD_BrainstemEvokedPotentialsCost')
HEARING_ANNUAL = SV + AU + SP
IMPLANT = value('BD_CochlearImplantCost')
IMPLANT_PROPORTION = value('BD_SevereHearingLossProportion')
HEARING_AID = value('BD_HearingAidCost') + AU + SV                                                # every 4 years up to 16, every 6 years thereafter
OPTIC_ONCE = SV + VA + value('BD_VisuallyEvokedPotentialsCost')
OPTIC_ANNUAL = SV + VA
# Screening: the specificity of the first test comes from the recall rate, and that of both tests is the specificity of the screening
RECALL = value('BD_RecallRate')
SPECIFICITY_FIRST = 1 - (RECALL - PREVALENCE) / (1 - PREVALENCE)
SPECIFICITY = value('BD_ScreeningSpecificity')
# Hazards of the profound cases without treatment
AD = hazard(value('BD_DeathRisk'))
AS, AH, AK = hazard(value('BD_Seizures_Risk')), hazard(value('BD_Hypotonia_Risk')), hazard(value('BD_SkinProblems_Risk'))
A = AS + AH + AK
C1, C2, C3 = hazard(value('BD_CognitiveDeficit_Risk')), hazard(value('BD_HearingLoss_Risk')), hazard(value('BD_OpticAtrophy_Risk'))
CS = C1 + C2 + C3
DIS_SEIZURES, DIS_COGNITIVE, DIS_HEARING = value('BD_SeizuresDisutility'), value('BD_CognitiveDeficitDisutility'), value('BD_HearingLossDisutility')


def hearing_loss(t, v_end, annual_16_end):
    """Costs of a hearing loss at t, given the expected discount factor of the end of the life and the expected annual(16, end)"""
    return (HEARING_ONCE * v(t) + HEARING_ANNUAL * (v(t) - v_end) / L3 + IMPLANT_PROPORTION * IMPLANT * v(t)
            + (1 - IMPLANT_PROPORTION) * HEARING_AID * (annual(t, 16) / 4 + annual_16_end / 6))


def article_profound_without_screening():
    """Cost, QALYs and life years (undiscounted) of a profound case without screening in the article: the whole natural history"""
    alive = math.exp(-AD)                                  # alive at 1 year
    p_cognitive = 1 - math.exp(-C1)
    v_end_alive = p_cognitive * v(LC) + (1 - p_cognitive) * v(L)
    cost = HOSPITALIZATION * sum(simpson(lambda t, a=a: a * math.exp(-(a + AD) * t) * v(t), 0, 1) for a in (AS, AH, AK))
    cost += ICU * simpson(lambda t: AD * math.exp(-AD * t) * v(t), 0, 1)

    # Diagnosis and management from the first symptom: an acute one at t, alive then...
    def v_end_after_acute(t):
        return simpson(lambda s: AD * math.exp(-AD * (s - t)) * v(s), t, 1, 200) + math.exp(-AD * (1 - t)) * v_end_alive
    cost += simpson(lambda t: A * math.exp(-(A + AD) * t) * (DIAGNOSIS * v(t) + MANAGEMENT_PROFOUND * (v(t) - v_end_after_acute(t)) / L3), 0, 1, 400)

    # ...or, without acute symptoms, a chronic one at t (the cognitive deficit may be that one, or appear later)
    def v_end_after_chronic(t):
        p = C1 / CS + (1 - C1 / CS) * (1 - math.exp(-C1 * (2 - t)))
        return p * v(LC) + (1 - p) * v(L)
    cost += math.exp(-(A + AD)) * simpson(lambda t: CS * math.exp(-CS * (t - 1)) * (DIAGNOSIS * v(t) + MANAGEMENT_PROFOUND * (v(t) - v_end_after_chronic(t)) / L3), 1, 2)
    # The chronic symptoms, independent of each other
    cost += alive * simpson(lambda t: C1 * math.exp(-C1 * (t - 1)) * (COGNITIVE_ONCE * v(t) + COGNITIVE_ANNUAL * annual(t, LC)), 1, 2)
    annual_16_end = p_cognitive * annual(16, LC) + (1 - p_cognitive) * annual(16, L)
    cost += alive * simpson(lambda t: C2 * math.exp(-C2 * (t - 1)) * hearing_loss(t, v_end_alive, annual_16_end), 1, 2)
    cost += alive * simpson(lambda t: C3 * math.exp(-C3 * (t - 1)) * (OPTIC_ONCE * v(t) + OPTIC_ANNUAL * (v(t) - v_end_alive) / L3), 1, 2)
    # QALYs: the base utility over the life, minus the seizures (until 1 year of age or the death), the cognitive deficit, and the hearing loss
    # until the cognitive deficit, if it appears later
    v_end = simpson(lambda t: AD * math.exp(-AD * t) * v(t), 0, 1) + alive * v_end_alive
    qalys = U * (1 - v_end) / L3
    qalys -= DIS_SEIZURES * simpson(lambda t: AS * math.exp(-(AS + AD) * t) * simpson(lambda r: math.exp(-AD * (r - t)) * v(r), t, 1, 200), 0, 1, 400)
    qalys -= alive * DIS_COGNITIVE * simpson(lambda t: C1 * math.exp(-C1 * (t - 1)) * annual(t, LC), 1, 2)

    def hearing_disutility(th):
        return math.exp(-C1) * annual(th, L) + simpson(lambda tc: C1 * math.exp(-C1 * (tc - 1)) * annual(th, tc), th, 2, 200)
    qalys -= alive * DIS_HEARING * simpson(lambda t: C2 * math.exp(-C2 * (t - 1)) * hearing_disutility(t), 1, 2, 400)
    life_years = simpson(lambda t: AD * math.exp(-AD * t) * t, 0, 1) + alive * (p_cognitive * LC + (1 - p_cognitive) * L)
    return cost, qalys, life_years


def knowledge_profound_without_screening():
    """Cost, QALYs and life years (undiscounted) of a profound case without screening in the knowledge model: the first symptom leads to the
    diagnosis, and the biotin prevents the symptoms and the death that have not happened yet"""
    r = AD + A
    first = lambda t: math.exp(-r * t)
    cost = simpson(lambda t: first(t) * (AD * ICU * v(t) + A * ((HOSPITALIZATION + DIAGNOSIS) * v(t) + MANAGEMENT_PROFOUND * annual(t, L))), 0, 1)
    qalys = simpson(lambda t: first(t) * (AD * U * annual(0, t) + A * U * annual(0, L) - AS * DIS_SEIZURES * annual(t, 1)), 0, 1)
    life_years = simpson(lambda t: first(t) * (AD * t + A * L), 0, 1)
    none = math.exp(-r)                                    # no symptom and alive at 1 year
    chronic = lambda t: math.exp(-CS * (t - 1))
    cost += none * simpson(lambda t: chronic(t) * (
        C1 * (COGNITIVE_ONCE * v(t) + COGNITIVE_ANNUAL * annual(t, LC) + DIAGNOSIS * v(t) + MANAGEMENT_PROFOUND * annual(t, LC))
        + C2 * (hearing_loss(t, v(L), annual(16, L)) + DIAGNOSIS * v(t) + MANAGEMENT_PROFOUND * annual(t, L))
        + C3 * (OPTIC_ONCE * v(t) + OPTIC_ANNUAL * annual(t, L) + DIAGNOSIS * v(t) + MANAGEMENT_PROFOUND * annual(t, L))), 1, 2)
    qalys += none * simpson(lambda t: chronic(t) * (C1 * (U * annual(0, LC) - DIS_COGNITIVE * annual(t, LC)) + C2 * (U * annual(0, L) - DIS_HEARING * annual(t, L))
                                                    + C3 * U * annual(0, L)), 1, 2)
    life_years += none * simpson(lambda t: chronic(t) * (C1 * LC + (C2 + C3) * L), 1, 2)
    healthy = none * math.exp(-CS)
    qalys += healthy * U * annual(0, L)
    life_years += healthy * L
    return cost, qalys, life_years


def population(profound_without_screening):
    """Results per newborn of each arm, and the incremental ones"""
    full = U * annual(0, L)
    detected = TEST + (TEST + BLOOD) + DIAGNOSIS                                                    # both tests, the confirmation and the follow-up at the diagnosis
    non_diseased = TEST + (1 - SPECIFICITY_FIRST) * (TEST + BLOOD) + (1 - SPECIFICITY) * CONFIRMATION
    screening = {
        'cost': PREVALENCE * (PROFOUND * (detected + MANAGEMENT_PROFOUND * annual(0, L)) + (1 - PROFOUND) * (detected + MANAGEMENT_PARTIAL * annual(0, L)))
                + (1 - PREVALENCE) * non_diseased,
        'qalys': full,
        'lifeYears': L,
    }
    cost, qalys, life_years = profound_without_screening()
    without = {
        'cost': PREVALENCE * PROFOUND * cost,
        'qalys': PREVALENCE * (PROFOUND * qalys + (1 - PROFOUND) * full) + (1 - PREVALENCE) * full,
        'lifeYears': PREVALENCE * (PROFOUND * life_years + (1 - PROFOUND) * L) + (1 - PREVALENCE) * L,
    }
    return screening, without, (cost, qalys, life_years)


if __name__ == '__main__':
    for name, model in (('BD_ExperimentArticle', article_profound_without_screening), ('BD_ExperimentKnowledge', knowledge_profound_without_screening)):
        screening, without, profound = population(model)
        print(name)
        print('  profound case without screening: cost %r, QALYs %r, life years %r' % profound)
        print('  screening:    ', {k: repr(x) for k, x in screening.items()})
        print('  no screening: ', {k: repr(x) for k, x in without.items()})
        d_cost, d_qalys = screening['cost'] - without['cost'], screening['qalys'] - without['qalys']
        print('  incremental cost %r, incremental QALYs %r, ICER %r' % (d_cost, d_qalys, d_cost / d_qalys))
