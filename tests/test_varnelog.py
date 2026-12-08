"""Teste les foncitons présentes dans varnelog.py"""

import math

import msprime
import numpy as np
import pytest
from scipy import stats

from bridge.ancestry_simulation import (
    build_matrix_microsat_per_locus,
    microsat_mutation_simulation_per_locus,
)
from bridge.demography_builder import build_demography, rescale_demography
from bridge.scenario_parser import parse_scenario_block
from bridge.summary_statistics import compute_VAR
from bridge.varnelog import (
    _check_varnelog_parameters,
    _compute_horizon_Dstar,
    add_varnelog,
    varnelog_segments,
    verhulst_N,
)


def test_verhulst_N():
    s1 = 1
    s2 = 10
    r = 3
    # Cas 1 : NF < NS croissance
    NF = 20
    NS = 50

    assert verhulst_N(s1, NF, NS, r) < verhulst_N(s2, NF, NS, r)
    assert verhulst_N(0, NF, NS, r) == pytest.approx(NF)
    assert verhulst_N(1000, NF, NS, r) == pytest.approx(NS)
    assert verhulst_N(s1, NF, NS, r=3) == pytest.approx(46.5, abs=1e-1)

    # Cas 2 : NF > NS décroissance
    NF = 50
    NS = 20
    assert verhulst_N(s1, NF, NS, r) > verhulst_N(s2, NF, NS, r)
    # Cas 3 : NF = NS constant
    NF = 20
    NS = 20
    assert verhulst_N(s1, NF, NS, r) == verhulst_N(s2, NF, NS, r)


def test_compute_horizon_Dstar():
    # Cas abs(A) > 1e-12
    NF = 10
    NS = 100
    r = 3
    Dstar = _compute_horizon_Dstar(NF, NS, r)
    assert verhulst_N(Dstar, NF, NS, r) == pytest.approx(NS / 1.001)

    # Cas abs(A) <= 1e-12
    NF = 5
    NS = 5
    r = 3
    assert _compute_horizon_Dstar(NF, NS, r) == 1


# Tests concernant _check_varnelog_parameters


def test_check_varnelog_parameters():
    # Test ok
    NF = 10
    NS = 10
    r = 0.2
    assert _check_varnelog_parameters(NF, NS, r) is None

    # r < 0
    NF = 10
    NS = 10
    r = -0.2
    with pytest.raises(ValueError, match="Le taux de croissance"):
        _check_varnelog_parameters(NF, NS, r)

    # NF < 1
    NF = 0
    NS = 10
    r = 0.2
    with pytest.raises(ValueError, match="La taille des populations"):
        _check_varnelog_parameters(NF, NS, r)

    # NS < 1
    NF = 10
    NS = -10
    r = 0.2
    with pytest.raises(ValueError, match="La taille des populations"):
        _check_varnelog_parameters(NF, NS, r)


# Tests concernant varnelog_segments

varnelog_parameters = [
    (0, 60, 70, 20, 5000, 0.2, 20),  #'normal'
    (0, 60, 70, 20, 5000, 0.01, 20),  # little r
    (0, 60, 70, 20, 5000, 10, 20),  # huge r
    (0, 60, 60, 20, 5000, 0.2, 20),  # t1=tF
    (0, 40, 50, 20, 5000, 0.2, 20),  # t1<tF
    (0, 60, 70, 20000, 5000, 0.2, 20),  # NF > NS
    (0, 60, 70, 5000, 5000, 0.2, 20),  # NF = NS
    (0, 60, 60, 20000, 5000, 0.2, 20),  # t1=tF et NF>NS
]


@pytest.mark.parametrize("t0, t1, tF, NF, NS, r, K", varnelog_parameters)
def test_varnelog_segments_are_contiguous(t0, t1, tF, NF, NS, r, K):
    results = varnelog_segments(t0, t1, tF, NF, NS, r, K)

    for k in range(len(results) - 1):
        assert results[k][1] == results[k + 1][0]
        assert results[k][0] < results[k + 1][0]
        assert results[k][1] < results[k + 1][1]
    assert results[0][0] == t0


@pytest.mark.parametrize("t0, t1, tF, NF, NS, r, K", varnelog_parameters)
def test_varnelog_segments_isolate_founding_generation(t0, t1, tF, NF, NS, r, K):
    results = varnelog_segments(t0, t1, tF, NF, NS, r, K)
    assert results[-1][1] == t1
    if t1 == tF:
        assert results[-1] == (tF - 1, tF, NF)


def test_varnelog_segments_with_wrong_fondation_time():
    with pytest.raises(ValueError, match="dépasse la fondation"):
        varnelog_segments(t0=0, t1=40, tF=30, NF=20, NS=5000, r=0.2, K=20)


@pytest.mark.parametrize("t0, t1, tF, NF, NS, r, K", varnelog_parameters)
def test_varnelog_segments_count_is_bounded(t0, t1, tF, NF, NS, r, K):
    results = varnelog_segments(t0, t1, tF, NF, NS, r, K)
    assert len(results) <= K + 2


@pytest.mark.parametrize("t0, t1, tF, NF, NS, r, K", varnelog_parameters)
def test_varnelog_segments_harmonic_mean(t0, t1, tF, NF, NS, r, K):
    results = varnelog_segments(t0, t1, tF, NF, NS, r, K)
    for a, b, N in results:
        s1 = tF - b
        s2 = tF - a
        inv = sum(1 / verhulst_N(k, NF, NS, r) for k in range(s1, s2))
        moyenne = (s2 - s1) / inv
        assert pytest.approx(moyenne, abs=0.5) == N


def test_varnelog_segments_with_negative_growth_rate():
    with pytest.raises(ValueError, match="Le taux de croissance r=-2"):
        varnelog_segments(t0=2, t1=3, tF=3, NF=3, NS=3, r=-2, K=5)


def test_varnelog_segments_with_negative_NF():
    with pytest.raises(ValueError, match="La taille des populations fondatrice"):
        varnelog_segments(t0=2, t1=3, tF=3, NF=-3, NS=3, r=2, K=5)


def test_varnelog_segments_with_negative_NS():
    with pytest.raises(ValueError, match="La taille des populations fondatrice"):
        varnelog_segments(t0=2, t1=3, tF=3, NF=3, NS=-3, r=2, K=5)


def test_add_varnelog_with_inversed_time():
    demography = msprime.Demography()
    with pytest.raises(ValueError, match="la fondation tF doit être plus ancienne"):
        add_varnelog(
            demography=demography, pop="pop3", tL=4, tF=3, NF=3, NS=3, r=2, K=3
        )


# Tests concernant add_varnelog
def _build_demography(tL, tF, NF, NS, r, mode):
    demography = msprime.Demography()
    demography.add_population(name="pop1", initial_size=NS)
    demography.add_population(name="pop2", initial_size=100)
    add_varnelog(demography, "pop1", tL, tF, NF, NS, r, mode=mode, K=20)
    demography.add_population_split(time=tF, derived=["pop1"], ancestral="pop2")
    demography.sort_events()
    return demography


def test_add_varnelog_exact_mode():
    tL = 0
    tF = 30
    NF = 20
    NS = 5000
    r = 0.2
    demography = _build_demography(tL=tL, tF=tF, NF=NF, NS=NS, r=r, mode="exact")
    epochs = demography.debug().epochs
    epochs_before_tF = [epoch for epoch in epochs if epoch.start_time < tF]
    assert len(epochs_before_tF) == tF - tL
    for epoch in epochs_before_tF:
        pop1 = epoch.populations[demography["pop1"].id]
        start_size = pop1.start_size
        assert start_size == pytest.approx(
            verhulst_N(tF - 1 - epoch.start_time, NF, NS, r)
        )

    for epoch in epochs:
        pop2 = epoch.populations[demography["pop2"].id]
        assert pop2.start_size == pop2.end_size


def test_add_varnelog_exact_mode_negative_r():
    tL = 0
    tF = 30
    NF = 20
    NS = 5000
    r = -0.2
    with pytest.raises(ValueError, match="Le taux de croissance r=-0.2"):
        _build_demography(tL, tF, NF, NS, r, mode="exact")


def test_add_varnelog_exact_mode_wrong_NF():
    tL = 0
    tF = 30
    NF = 0.5
    NS = 5000
    r = 0.2
    with pytest.raises(ValueError, match="La taille des populations fondatrice"):
        _build_demography(tL, tF, NF, NS, r, mode="exact")


def test_add_varnelog_harmonic_mode():
    tL = 0
    tF = 30
    NF = 20
    NS = 5000
    r = 0.2
    K = 20
    demography = _build_demography(tL=tL, tF=tF, NF=NF, NS=NS, r=r, mode="harmonic")
    epochs = demography.debug().epochs
    epochs_before_tF = [epoch for epoch in epochs if epoch.start_time < tF]
    assert 1 <= len(epochs_before_tF) <= K + 2
    for epoch in epochs_before_tF:
        pop1 = epoch.populations[demography["pop1"].id]
        s1 = int(tF - epoch.end_time)
        s2 = int(tF - epoch.start_time)
        inv = sum(1 / verhulst_N(k, NF, NS, r) for k in range(s1, s2))
        moyenne = (s2 - s1) / inv
        start_size = pop1.start_size
        assert start_size == pytest.approx(moyenne, abs=0.5)

    for epoch in epochs:
        pop2 = epoch.populations[demography["pop2"].id]
        assert pop2.start_size == pop2.end_size


def test_add_varnelog_after_tF():
    tL = 0
    tF = 30
    NF = 20
    NS = 5000
    r = 0.2
    for mode in ["exact", "harmonic"]:
        demography = _build_demography(tL=tL, tF=tF, NF=NF, NS=NS, r=r, mode=mode)
        epochs = demography.debug().epochs
        epochs_after_tF = [epoch for epoch in epochs if epoch.end_time >= tF]
        for epoch in epochs_after_tF:
            pop1 = epoch.populations[demography["pop1"].id]
            assert pop1.start_size == pop1.end_size

        for epoch in epochs:
            pop2 = epoch.populations[demography["pop2"].id]
            assert pop2.start_size == pop2.end_size


def test_add_varnelog_with_positive_tL():
    tL = 10
    tF = 50
    NF = 20
    NS = 5000
    r = 0.2
    for mode in ["exact", "harmonic"]:
        demography = _build_demography(tL=tL, tF=tF, NF=NF, NS=NS, r=r, mode=mode)
        epochs = demography.debug().epochs
        epochs_before_tL = [epoch for epoch in epochs if epoch.start_time < tL]

        for epoch in epochs_before_tL:
            pop1 = epoch.populations[demography["pop1"].id]
            assert pop1.start_size == NS

        for epoch in epochs:
            pop2 = epoch.populations[demography["pop2"].id]
            assert pop2.start_size == pop2.end_size


def test_add_varnelog_exact_long_horizon():
    tL = 10
    tF = 100
    NF = 20
    NS = 5000
    r = 0.2

    demography = _build_demography(tL=tL, tF=tF, NF=NF, NS=NS, r=r, mode="exact")
    epochs = demography.debug().epochs
    pop1_id = demography["pop1"].id

    kmax = math.ceil(_compute_horizon_Dstar(NF, NS, r))
    # Entre tL et tF - kmax (exclu) : époque ajoutée à NS.
    epochs_at_NS = [e for e in epochs if tL <= e.start_time < tF - kmax]
    assert len(epochs_at_NS) >= 1
    for epoch in epochs_at_NS:
        assert epoch.populations[pop1_id].start_size == NS

    # À tF - kmax : première génération de la phase logistique, k = kmax - 1.
    junction = [e for e in epochs if e.start_time == tF - kmax]
    assert len(junction) == 1
    size = junction[0].populations[pop1_id].start_size
    assert size == pytest.approx(verhulst_N(kmax - 1, NF, NS, r))
    # Au-delà de l'horizon (k = kmax >= Dstar), N est à moins de 0,1 % de NS :
    # c'est ce qui autorise à remplacer la suite par NS.
    assert verhulst_N(kmax, NF, NS, r) == pytest.approx(NS, rel=1e-3)


def _fraction_colaesced_with_varnelog(tL, tF, NF, NS, r, mode, ploidy, seed, factor):
    n_replicates = 20000
    demography = _build_demography(tL, tF, NF, NS, r, mode)
    if factor != 1.0:
        demography = rescale_demography(demography, factor)
    n_individuals = 1 if ploidy == 2 else 2  # toujours 2 lignées échantillonnées
    replicates = msprime.sim_ancestry(
        samples={"pop1": n_individuals},
        demography=demography,
        ploidy=ploidy,
        sequence_length=1,
        num_replicates=n_replicates,
        random_seed=seed,
    )
    tmrca = np.array([ts.first().tmrca(0, 1) for ts in replicates])
    before_foundation = tmrca[tmrca <= tF]
    return len(before_foundation), n_replicates


params = [
    (0, "exact", 2, 1),
    (0, "harmonic", 2, 1),
    (10, "exact", 2, 1),
    (10, "harmonic", 2, 1),
    (0, "exact", 1, 1),
    (0, "harmonic", 1, 1),
    (10, "exact", 1, 1),
    (10, "harmonic", 1, 1),
    (0, "exact", 2, 0.5),
    (0, "harmonic", 2, 0.5),
    (10, "exact", 2, 0.5),
    (10, "harmonic", 2, 0.5),
    (0, "exact", 1, 0.5),
    (0, "harmonic", 1, 0.5),
    (10, "exact", 1, 0.5),
    (10, "harmonic", 1, 0.5),
]


@pytest.mark.slow
@pytest.mark.parametrize("tL,mode,ploidy,factor", params)
def test_varnelog_effect(tL, mode, ploidy, factor):
    tF = 100
    NF = 20
    NS = 5000
    r = 0.2
    n_coalesced, n = _fraction_colaesced_with_varnelog(
        tL, tF, NF, NS, r, mode=mode, ploidy=ploidy, seed=42, factor=factor
    )

    somme = sum(
        1 / (factor * ploidy * verhulst_N(k, NF, NS, r)) for k in range(tF - tL)
    ) + tL / (factor * ploidy * NS)

    p = 1 - math.exp(-somme)
    result = stats.binomtest(n_coalesced, n, p)

    assert result.pvalue > 1e-3, (
        f"{n_coalesced}/{n} coalescences à t={tF}, attendu {p:.3f}"
    )


def test_add_varnelog_with_null_growth_rate():
    demography = msprime.Demography()
    with pytest.raises(ValueError, match="Le taux de croissance r=0"):
        add_varnelog(
            demography=demography, pop="pop3", tL=3, tF=4, NF=3, NS=3, r=0, K=3
        )


def test_add_varnelog_with_wrong_mode():
    demography = msprime.Demography()
    with pytest.raises(ValueError, match="mode = 'harmonic' ou 'exact'"):
        add_varnelog(
            demography=demography,
            pop="pop3",
            tL=3,
            tF=4,
            NF=3,
            NS=3,
            r=0.2,
            K=3,
            mode="coucou",
        )


def _expected_T2(
    tL: float, tF: float, NF: float, NS: float, r: float, N_anc: float, c: float
) -> float:
    """
    Calcule l'espérance E[T2] (générations) d'une paire de copies de pop1 sous le coalescent continu

    Args :
        tL (float): temps de début de la phase logistique (générations)
        tF (float): temps de fondation de la population (générations)
        NF (float): taille effective de la population fondatrice
        NS (float): taille effective de la population stable
        r (float): taux de croissance logistique
        c (float): facteur d'échelle pour la taille effective

    Returns:
        float: espérance E[T2] (générations)
    """

    total = 0
    Lambda = 0
    for j in range(tF):
        if j < tL:
            lambda_j = 1 / (c * NS)
        else:
            lambda_j = 1 / (c * verhulst_N(tF - 1 - j, NF, NS, r))
        total += math.exp(-Lambda) * ((1 - math.exp(-lambda_j)) / lambda_j)
        Lambda += lambda_j
    total += math.exp(-Lambda) * c * N_anc
    return total


def test_expected_T2_constant():
    tL = 0
    tF = 10
    NF = 20
    NS = 20
    r = 0.2  # pas d'effet si NS = NF
    N_anc = 20
    c = 1.0
    expected_T2 = _expected_T2(tL, tF, NF, NS, r, N_anc, c)
    assert expected_T2 == pytest.approx(N_anc, rel=1e-6)


params = [(0, 10, 20, 20), (10, 50, 20, 20)]


@pytest.mark.parametrize("tL,tF,NF,NS", params)
def test_expected_T2_two_sizes(tL, tF, NF, NS):
    r = 0.2
    N_anc = 1000
    c = 1.0
    theorical_result = (
        c * NS * (1 - math.exp(-tF / (c * NS))) + math.exp(-tF / (c * NS)) * c * N_anc
    )
    expected_T2 = _expected_T2(tL, tF, NF, NS, r, N_anc, c)
    assert expected_T2 == pytest.approx(theorical_result, rel=1e-6)


def test_expected_T2_huge_r():
    tL = 0
    tF = 10
    NF = 20
    NS = 5000
    r = 50.0  # croissance très rapide, on s'attend à ce que E[T2] soit proche de NF
    N_anc = 1000
    c = 1.0
    a = (tF - 1) / (c * NS)
    b = 1 / (c * NF)
    # Avec r grand, trois tailles constantes
    theorical_result = (
        c * NS * (1 - math.exp(-a))
        + math.exp(-a) * c * NF * (1 - math.exp(-b))
        + math.exp(-a - b) * c * N_anc
    )
    expected_T2 = _expected_T2(tL, tF, NF, NS, r, N_anc, c)
    assert expected_T2 == pytest.approx(theorical_result, rel=1e-6)


@pytest.mark.parametrize(
    "tL,mode", [(0, "exact"), (0, "harmonic"), (10, "exact"), (10, "harmonic")]
)
@pytest.mark.slow
def test_expected_T2_logistique(tL, mode):
    tL = tL
    tF = 100
    NF = 20
    NS = 5000
    r = 0.2
    mode = mode
    N_anc = 100
    factor = 0.5
    ploidy = 2
    seed = 42
    n_replicates = 20000
    c = factor * ploidy
    demography = _build_demography(tL, tF, NF, NS, r, mode)
    if factor != 1.0:
        demography = rescale_demography(demography, factor)
    n_individuals = 1 if ploidy == 2 else 2  # toujours 2 lignées échantillonnées
    replicates = msprime.sim_ancestry(
        samples={"pop1": n_individuals},
        demography=demography,
        ploidy=ploidy,
        sequence_length=1,
        num_replicates=n_replicates,
        random_seed=seed,
    )
    tmrca = np.array([ts.first().tmrca(0, 1) for ts in replicates])
    mean_tmrca = np.mean(tmrca)
    theorical_result = _expected_T2(tL, tF, NF, NS, r, N_anc, c)
    assert abs(mean_tmrca - theorical_result) < 4 * np.std(tmrca) / math.sqrt(
        n_replicates
    )


def test_expected_T2_link_VAR():
    block = """
        scenario 1 [0.16667] (5)
        N1 N2
        0 sample 1
        0 sample 2
        t2  VARNELOG 1 NF r 
        t2  merge 2 1
        """
    scenario = parse_scenario_block(block)
    values = {"N1": 1000, "N2": 100, "t1": 10, "NF": 20, "r": 0.05, "t2": 100}
    num_replicates = 10000
    mu = 0.01
    demography = build_demography(scenario, values)
    replicates = msprime.sim_ancestry(
        samples={"pop1": 2},
        demography=demography,
        ploidy=2,
        sequence_length=1,
        random_seed=42,
        num_replicates=num_replicates,
    )
    root = np.zeros(201)
    root[100] = 1.0
    model = msprime.SMM(lo=0, hi=200, root_distribution=root)
    ts_mutated = [
        msprime.sim_mutations(t, rate=mu, model=model, random_seed=i + 1)
        for i, t in enumerate(replicates)
    ]
    var_per_locus = np.array(
        [
            compute_VAR([t], sample_names=["pop1"], list_motif_sizes=[1])["pop1"]
            for t in ts_mutated
        ]
    )
    expected_T2 = _expected_T2(
        tL=values["t1"],
        tF=values["t2"],
        NF=values["NF"],
        NS=values["N1"],
        r=values["r"],
        N_anc=values["N2"],
        c=2,
    )
    assert abs(np.mean(var_per_locus) - expected_T2 * mu) < 4 * np.std(
        var_per_locus
    ) / math.sqrt(num_replicates)


@pytest.mark.slow
def test_expected_T2_complete_pipeline(microsat_context_te1_modified):
    block = """
        scenario 1 [1] (9)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        0 sample 3 
        0 sample 4
        t2 VARNELOG 1 NF r
        t2 merge 2 1
        t3 merge 2 3
        t4 merge 2 4
        """

    scenario = parse_scenario_block(block)
    values = {
        "N1": 1000,
        "N2": 100,
        "N3": 1000,
        "N4": 1000,
        "t1": 10,
        "NF": 20,
        "r": 0.05,
        "t2": 100,
        "t3": 200,
        "t4": 500,
    }
    demography = build_demography(scenario, values)
    # Seuls les loci <A> (G1 de te1_modified) : c = 2. Les 5 loci <M> (G2) ont
    # 0,5·N copies effectives (c = 0,5) et partagent un même arbre par particule,
    # leurs écarts ne sont donc pas indépendants : ils relèvent d'un test à part.
    motif_by_autosomal_locus = {
        loc.name: loc.motif_size
        for loc in microsat_context_te1_modified.list_loci
        if loc.ms_or_seq == "M" and loc.heritage == "A"
    }
    assert len(motif_by_autosomal_locus) > 0
    expected_T2 = _expected_T2(
        tL=values["t1"],
        tF=values["t2"],
        NF=values["NF"],
        NS=values["N1"],
        r=values["r"],
        N_anc=values["N2"],
        c=2,
    )
    differences = []
    for seed in range(1, 201):
        mutated, _ = microsat_mutation_simulation_per_locus(
            microsat_context_te1_modified, demography, seed
        )
        _, params_per_locus, _ = build_matrix_microsat_per_locus(
            microsat_context_te1_modified, seed
        )
        for name, t in mutated.items():
            if name not in motif_by_autosomal_locus:
                continue
            mut_rate, pgeom, _ = params_per_locus[name]
            var_i = compute_VAR(
                [t],
                sample_names=["pop1", "pop2", "pop3", "pop4"],
                list_motif_sizes=[motif_by_autosomal_locus[name]],
            )["pop1"]
            expected_i = mut_rate * (1 + pgeom) / (1 - pgeom) ** 2 * expected_T2
            differences.append(var_i - expected_i)
    differences = np.array(differences)
    assert abs(differences.mean()) < 4 * differences.std() / math.sqrt(len(differences))
