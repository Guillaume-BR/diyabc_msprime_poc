"""Vérifie demography_builder : traduction d'un Scenario + valeurs de
paramètres tirées en msprime.Demography (merges, admixture, extraction des noms
de paramètres référencés)."""

import msprime
import numpy as np
import pytest
from conftest import _check_replace_modification, _se_mean
from msprime.demography import InstantaneousBottleneck, SimpleBottleneck
from scipy import stats
from scipy.linalg import expm

from bridge.demography_builder import (
    _most_recent_time_samples_pop,
    _size_in_force,
    build_demography,
    evaluate_expression,
    extract_referenced_names,
    get_parameter_names_used_by_scenario,
    rescale_demography,
)
from bridge.header_dataclasses import VarNeLogEvent
from bridge.observed_data import coalescence_coefficient
from bridge.scenario_parser import (
    check_scenario_logic,
    parse_header_scenarios,
    parse_scenario_block,
)
from bridge.summary_statistics import (
    compute_DM2,
    compute_FST,
    compute_HET,
    compute_NAL,
    compute_VAR,
)
from bridge.varnelog import add_varnelog


# Tests pour _size_in_force
def test_size_in_force():
    block = """
    scenario 1 [0.16667] (6)
    N1 N2 N3 
    0   sample 1
    0   sample 2
    0   sample 3
    t2  merge 2 1       
    t2  VARNELOG 1 NF r  
    t3  merge 3 2
    """
    values = {
        "N1": 1000,
        "N2": 2000,
        "N3": 3000,
        "NF": 500,
        "r": 0.2,
        "t2": 50,
        "t3": 100,
    }
    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    idx = next(i for i, e in enumerate(scenario.events) if isinstance(e, VarNeLogEvent))
    assert _size_in_force(scenario, idx, values) == values["N1"]


# Tests pour _most_recent_time_samples_pop
@pytest.mark.parametrize("pop", [1, 2, 3])
def test_most_recent_time_samples_pop(pop):
    block = f"""
    scenario 1 [0.16667] (6)
    N1 N2 N3 
    {pop}   sample 1
    0   sample 2
    t2  merge 2 1        
    """

    values = {
        "N1": 1000,
        "N2": 2000,
        "N3": 3000,
        "t2": 50,
    }
    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    assert _most_recent_time_samples_pop(scenario, values, 1) == pop


def test_most_recent_time_samples_pop_seriel():
    block = """
    scenario 1 [0.16667] (6)
    N1 N2
    0   sample 1
    0   sample 2
    20  sample 2 
    t3  merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 2000,
        "t3": 100,
    }
    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    assert _most_recent_time_samples_pop(scenario, values, 2) == 0.0


# Tests pour build_demography
def test_build_demography_human_scenario2_admixture(header_text):
    """Vérifie que build_demography traduit un SplitEvent en événement msprime
    Admixture avec les bonnes populations et proportions (rate, 1-rate)."""
    scenarios = parse_header_scenarios(header_text)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "ra": 0.3,
    }

    demography = build_demography(scenario2, values)

    admixtures = [
        event
        for event in demography.events
        if isinstance(event, msprime.demography.Admixture)
    ]
    assert len(admixtures) == 1
    admixture = admixtures[0]
    assert admixture.time == 10
    assert admixture.derived == "pop1"
    assert admixture.ancestral == ["pop4", "pop2"]
    assert admixture.proportions == pytest.approx([0.3, 0.7])


def test_build_demography_human_scenario2_modified(header_text):
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "t1 split 1 4 2 3 r1 r2"
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "r1": 0.3,
        "r2": 0.2,
    }

    demography = build_demography(scenario2, values)

    admixtures = [
        event
        for event in demography.events
        if isinstance(event, msprime.demography.Admixture)
    ]
    assert len(admixtures) == 1
    admixture = admixtures[0]
    assert admixture.time == 10
    assert admixture.derived == "pop1"
    assert admixture.ancestral == ["pop4", "pop2", "pop3"]
    assert admixture.proportions == pytest.approx([0.3, 0.2, 0.5])


def test_build_demography_with_sum_proportions_greater_than_one(header_text):
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "t1 split 1 4 2 3 r1 r2"
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    # Garde avec

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "r1": 0.3,
        "r2": 0.8,  # somme > 1
    }
    with pytest.raises(ValueError, match="La somme des taux d'admixture"):
        build_demography(scenario2, values)


def test_build_demography_with_negative_proportions(header_text):
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "t1 split 1 4 2 3 r1 r2"
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "r1": -0.3,  # négatif
        "r2": 0.5,
    }
    with pytest.raises(ValueError, match="Un des taux d'admixture est négatif"):
        build_demography(scenario2, values)


def test_build_demography_with_three_ancestral_populations(header_text):
    """Vérifie que build_demography traduit un SplitEvent en événement msprime
    Admixture avec les bonnes populations et proportions (rate1, rate2, 1 - rate1 - rate2)."""
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "t1 split 1 4 2 3 r1 r2"
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "r1": 0.3,
        "r2": 0.2,
    }

    demography = build_demography(scenario2, values)

    samples = {"pop1": 150, "pop2": 150, "pop3": 150, "pop4": 150}
    ts = msprime.sim_ancestry(
        samples=samples,
        demography=demography,
        sequence_length=1,
        random_seed=42,
        record_migrations=True,
    )

    mig = ts.tables.migrations
    mask = (mig.time == values["t1"]) & (mig.source == demography["pop1"].id)
    dest = mig.dest[mask]
    _, counts = np.unique(
        dest, return_counts=True
    )  # Attention, counts dans l'ordre des populations déclarées dans l'ordre de msprime pop2,pop3,pop4

    # Bon ordre
    _, p_value = stats.chisquare(
        f_obs=counts,
        f_exp=np.array([values["r2"], 1 - values["r1"] - values["r2"], values["r1"]])
        * np.sum(counts),
    )
    assert p_value > 0.001

    # Ordre permuté
    _, p_value = stats.chisquare(
        f_obs=counts,
        f_exp=np.array([values["r1"], 1 - values["r1"] - values["r2"], values["r2"]])
        * np.sum(counts),
    )
    assert p_value < 0.001


def test_demography_builder_with_migration(header_text):
    header_text_modified = _check_replace_modification(
        header_text,
        "t1 split 1 4 2 ra",
        "tm1 mig 1 4 r1\n tm2 mig 1 4 r2\n t1 split 1 4 2 ra",
    )

    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 2000,
        "t2": 5000,
        "tm1": 50,
        "tm2": 1000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "ra": 0.3,
        "r1": 0.2,
        "r2": 0.0,
    }

    demography = build_demography(scenario2, values)
    assert demography.debug().epochs[1].migration_matrix[0, 3] == 0.2
    assert demography.debug().epochs[1].migration_matrix[3, 0] == 0.0
    assert demography.debug().epochs[2].migration_matrix[0, 3] == 0.0


def test_demography_builder_with_bottleneck():
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 1000,
        "tbn": 10,
        "p": 0.6,
        "tibn": 20,
        "s": 100,
        "t1": 500,
    }

    scenario = parse_scenario_block(block)
    demography = build_demography(scenario, values)
    assert (
        SimpleBottleneck(time=10, population="pop1", proportion=0.6)
        in demography.events
    )
    assert (
        InstantaneousBottleneck(time=20, population="pop2", strength=100)
        in demography.events
    )


def test_demography_builder_with_wrong_simple_bottleneck():
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 1000,
        "tbn": 10,
        "p": -0.6,
        "tibn": 20,
        "s": 100,
        "t1": 500,
    }

    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="comprise entre 0 et 1 : -0.6."):
        build_demography(scenario, values)

    # Temps de départ du bottleneck à 0
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 1000,
        "tbn": 0,
        "p": 0.6,
        "tibn": 20,
        "s": 100,
        "t1": 500,
    }

    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Bottleneck silencieux et sans effet"):
        build_demography(scenario, values)


def test_demography_builder_with_wrong_instantaneous_bottleneck():
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 1000,
        "tbn": 10,
        "p": 0.6,
        "tibn": 20,
        "s": -100,
        "t1": 500,
    }

    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="instantané doit être positive : -100"):
        build_demography(scenario, values)


@pytest.mark.parametrize(
    "tL,mode", [(0, "harmonic"), (0, "exact"), (10, "harmonic"), (10, "exact")]
)
def test_demography_builder_with_varnelog(tL, mode):
    block = f"""
        scenario 1 [0.16667] (4)
        N1 N2 
        {tL} sample 1
        0 sample 2
        t2 VARNELOG 1 NF r 
        t2 merge 2 1
        """
    values = {"N1": 1000, "N2": 5000, "t1": 10, "NF": 50, "r": 0.2, "t2": 50}

    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    demography = build_demography(scenario, values, varnelog_mode=mode)

    # Démographie construite à la main
    time_start = tL  # _most_recent_time_samples_pop(scenario, values, 1)
    time_found = values["t2"]
    NS = values["N1"]
    NF = values["NF"]
    r = values["r"]
    oracle_demography = msprime.Demography()
    oracle_demography.add_population(
        initial_size=values["N1"], name="pop1", initially_active=True
    )
    oracle_demography.add_population(
        initial_size=values["N2"], name="pop2", initially_active=True
    )
    add_varnelog(
        oracle_demography, "pop1", time_start, time_found, NF, NS, r, mode=mode
    )
    oracle_demography.add_population_split(
        time=time_found, derived=["pop1"], ancestral="pop2"
    )
    oracle_demography.sort_events()

    assert len(demography.debug().epochs) == len(oracle_demography.debug().epochs)
    for e, oracle_e in zip(
        demography.debug().epochs, oracle_demography.debug().epochs, strict=True
    ):
        assert e.start_time == oracle_e.start_time
        assert e.end_time == oracle_e.end_time

        for name in ("pop1", "pop2"):
            pid = demography[name].id
            assert e.populations[pid].start_size == oracle_e.populations[pid].start_size


@pytest.mark.parametrize("mode", ["harmonic", "exact"])
def test_demography_builder_with_varne_on_other_pop(mode):
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 
        0 sample 1
        0 sample 2
        t1 varne 2 Nbn1
        t3 VARNELOG 1 NF r 
        t3 merge 2 1
        """
    values = {
        "N1": 1000,
        "N2": 5000,
        "t0": 5,
        "t1": 10,
        "Nbn1": 500,
        "NF": 50,
        "r": 0.2,
        "t3": 50,
    }

    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    demography = build_demography(scenario, values, varnelog_mode=mode)

    # Démographie construite à la main
    time_start = 0.0  # _most_recent_time_samples_pop(scenario, values, 1)
    time_found = values["t3"]
    NS = values["N1"]
    NF = values["NF"]
    r = values["r"]
    oracle_demography = msprime.Demography()
    oracle_demography.add_population(
        initial_size=values["N1"], name="pop1", initially_active=True
    )
    oracle_demography.add_population(
        initial_size=values["N2"], name="pop2", initially_active=True
    )
    oracle_demography.add_population_parameters_change(
        time=values["t1"], population="pop2", initial_size=values["Nbn1"]
    )
    add_varnelog(
        oracle_demography, "pop1", time_start, time_found, NF, NS, r, mode=mode
    )
    oracle_demography.add_population_split(
        time=time_found, derived=["pop1"], ancestral="pop2"
    )
    oracle_demography.sort_events()

    assert len(demography.debug().epochs) == len(oracle_demography.debug().epochs)
    assert len(demography.debug().epochs) > 3
    for e, oracle_e in zip(
        demography.debug().epochs, oracle_demography.debug().epochs, strict=True
    ):
        assert e.start_time == oracle_e.start_time
        assert e.end_time == oracle_e.end_time

        for name in ("pop1", "pop2"):
            pid = demography[name].id
            assert e.populations[pid].start_size == oracle_e.populations[pid].start_size


@pytest.mark.parametrize("mode", ["harmonic", "exact"])
def test_demography_builder_with_rescale(mode):
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 
        0 sample 1
        0 sample 2
        t2 VARNELOG 1 NF r 
        t2 merge 2 1
        """
    values = {"N1": 1000, "N2": 5000, "NF": 50, "r": 0.2, "t2": 50}

    factor = 0.5
    scenario = parse_scenario_block(block)
    check_scenario_logic(scenario)
    demography = build_demography(scenario, values, varnelog_mode=mode)
    rescaled = rescale_demography(demography, factor=factor)
    # Démographie construite à la main
    time_start = 0.0  # _most_recent_time_samples_pop(scenario, values, 1)
    time_found = values["t2"]
    NS = values["N1"]
    NF = values["NF"]
    r = values["r"]
    oracle_demography = msprime.Demography()
    oracle_demography.add_population(
        initial_size=values["N1"], name="pop1", initially_active=True
    )
    oracle_demography.add_population(
        initial_size=values["N2"], name="pop2", initially_active=True
    )
    add_varnelog(
        oracle_demography, "pop1", time_start, time_found, NF, NS, r, mode=mode
    )
    oracle_demography.add_population_split(
        time=time_found, derived=["pop1"], ancestral="pop2"
    )
    oracle_demography.sort_events()

    assert len(rescaled.debug().epochs) == len(oracle_demography.debug().epochs)
    assert len(rescaled.debug().epochs)
    for e, oracle_e in zip(
        rescaled.debug().epochs, oracle_demography.debug().epochs, strict=True
    ):
        assert e.start_time == oracle_e.start_time
        assert e.end_time == oracle_e.end_time

        for name in ("pop1", "pop2"):
            pid = rescaled[name].id
            assert e.populations[pid].start_size == pytest.approx(
                factor * oracle_e.populations[pid].start_size
            )


def test_demography_builder_with_symmetric_migration(header_text):
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "tm1 smig 1 4 r1\n t1 split 1 4 2 ra"
    )

    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "tm1": 5,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "ra": 0.1,
        "r1": 0.3,
    }

    demography = build_demography(scenario2, values)
    assert demography.debug().epochs[1].migration_matrix[0, 3] == 0.3
    assert demography.debug().epochs[1].migration_matrix[3, 0] == 0.3


def test_demography_builder_with_wrong_migration_rate(header_text):
    header_text_modified = _check_replace_modification(
        header_text, "t1 split 1 4 2 ra", "tm1 smig 1 4 r1\n t1 split 1 4 2 ra"
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "tm1": 5,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
        "ra": 0.2,
        "r1": -0.3,
    }

    with pytest.raises(
        ValueError, match="Le taux de migration doit être supérieur ou égal à 0"
    ):
        build_demography(scenario2, values)


def test_get_parameter_names_used_by_scenario2(header_text):
    """Vérifie que le taux d'admixture 'ra' est bien inclus dans les paramètres
    référencés par un scénario qui contient un SplitEvent -- sinon il serait
    exclu à tort des colonnes du reftable.bin pour ce scénario (même bug que
    celui déjà corrigé pour t11..t44)."""
    scenarios = parse_header_scenarios(header_text)
    scenario2 = next(s for s in scenarios if s.index == 2)

    used_names = get_parameter_names_used_by_scenario(scenario2)

    assert "ra" in used_names
    expected = {
        "N1",
        "N2",
        "N3",
        "N4",
        "t1",
        "ra",
        "t2",
        "d3",
        "Nbn3",
        "d4",
        "Nbn4",
        "N34",
        "t3",
        "d34",
        "Nbn34",
        "t4",
        "Na",
    }
    assert used_names == expected


def test_get_parameter_names_used_by_scenario_with_migration(header_text):
    """Vérifie que le taux demigration 'r1' est bien inclus dans les paramètres
    référencés par un scénario qui contient un MigrationEvent -- sinon il serait
    exclu à tort des colonnes du reftable.bin pour ce scénario (même bug que
    celui déjà corrigé pour t11..t44). Par contre le second taux littéral 0.0,
    lui n'est pas présent."""
    header_text_modified = _check_replace_modification(
        header_text,
        "t1 split 1 4 2 ra",
        "tm1 mig 1 4 r1\n tm2 mig 1 4 0.0\n t1 split 1 4 2 ra",
    )
    scenarios = parse_header_scenarios(header_text_modified)
    scenario2 = next(s for s in scenarios if s.index == 2)

    used_names = get_parameter_names_used_by_scenario(scenario2)

    assert "r1" in used_names
    expected = {
        "N1",
        "N2",
        "N3",
        "N4",
        "t1",
        "ra",
        "t2",
        "d3",
        "Nbn3",
        "d4",
        "Nbn4",
        "N34",
        "t3",
        "d34",
        "Nbn34",
        "t4",
        "Na",
        "tm1",
        "tm2",
        "r1",
    }
    assert used_names == expected


def test_get_parameter_used_by_scenario_with_bottleneck():
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    scenario = parse_scenario_block(block)
    used_names = get_parameter_names_used_by_scenario(scenario)
    assert {"tbn", "p", "tibn", "s"} <= used_names


def test_get_parameter_used_by_scenario_with_varnelog():
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 
        0 sample 1
        0 sample 2
        t1  VARNELOG 2 NF r 
        t2  merge 1 2
        """

    scenario = parse_scenario_block(block)
    used_names = get_parameter_names_used_by_scenario(scenario)
    assert used_names == {"N1", "N2", "t1", "t2", "NF", "r"}


def test_evaluate_expression():
    values = {"t1": 12.3, "t2": 4881.0, "d3": 35.0}

    assert evaluate_expression("t1", values) == 12.3
    assert evaluate_expression("0", values) == 0.0
    assert evaluate_expression("t2-d3", values) == 4881.0 - 35.0
    assert evaluate_expression("t2+d3", values) == 4881.0 + 35.0

    with pytest.raises(ValueError):
        evaluate_expression("inconnu", values)


def test_build_demography_scenario1(header_text):
    """Vérifie que build_demography produit la bonne structure d'événements
    pour le scénario 1 de human, avec des valeurs de paramètres fixées à la
    main (pas de tirage aléatoire ici, pour isoler le test de la logique de
    construction de la démographie)."""
    scenarios = parse_header_scenarios(header_text)
    scenario1 = next(s for s in scenarios if s.index == 1)

    # Valeurs choisies à la main, cohérentes avec les contraintes
    # (t4 > t3 > t2 > t2-d3, t2-d4 ; t3 > t3-d34)
    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
    }

    demography = build_demography(scenario1, values)

    # 4 populations créées
    assert len(demography.populations) == 4
    assert {p.name for p in demography.populations} == {"pop1", "pop2", "pop3", "pop4"}

    # Les événements de fusion sont bien présents, avec les bons temps
    splits = [
        e
        for e in demography.events
        if isinstance(e, msprime.demography.PopulationSplit)
    ]
    assert len(splits) == 3

    split_by_time = {s.time: s for s in splits}
    assert (
        split_by_time[10].derived == ["pop1"] and split_by_time[10].ancestral == "pop2"
    )
    assert (
        split_by_time[5000].derived == ["pop4"]
        and split_by_time[5000].ancestral == "pop3"
    )
    assert (
        split_by_time[8000].derived == ["pop3"]
        and split_by_time[8000].ancestral == "pop2"
    )


def test_extract_referenced_names():
    """Vérifie l'extraction de noms sur des cas simples."""
    assert extract_referenced_names("t1") == {"t1"}
    assert extract_referenced_names("0") == set()
    assert extract_referenced_names("t2-d3") == {"t2", "d3"}
    assert extract_referenced_names("t2+d3") == {"t2", "d3"}


def test_get_parameter_names_used_by_scenario1(header_text):
    """Vérifie que le scénario 1 référence bien exactement les 16 paramètres
    attendus (21 priors déclarés au total dans header.txt, moins
    ra/t11/t22/t33/t44 qui appartiennent aux scénarios 2-6)."""
    scenarios = parse_header_scenarios(header_text)
    scenario1 = next(s for s in scenarios if s.index == 1)

    used_names = get_parameter_names_used_by_scenario(scenario1)

    expected = {
        "N1",
        "N2",
        "N3",
        "N4",
        "t1",
        "t2",
        "d3",
        "Nbn3",
        "d4",
        "Nbn4",
        "N34",
        "t3",
        "d34",
        "Nbn34",
        "t4",
        "Na",
    }
    assert used_names == expected
    assert len(used_names) == 16


def test_rescale_demography(header_text):
    """Vérifie que la mise à l'échelle de la démographie fonctionne
    correctement."""
    scenarios = parse_header_scenarios(header_text)
    scenario1 = next(s for s in scenarios if s.index == 1)

    values = {
        "N1": 50000,
        "N2": 50000,
        "N3": 50000,
        "N4": 50000,
        "t1": 10,
        "t2": 5000,
        "d3": 30,
        "Nbn3": 200,
        "d4": 20,
        "Nbn4": 300,
        "N34": 60000,
        "t3": 8000,
        "d34": 25,
        "Nbn34": 250,
        "t4": 9000,
        "Na": 40000,
    }

    # Vérifie que les tailles de population sont bien mises à l'échelle
    demography = build_demography(scenario1, values)
    scaled_demography = rescale_demography(demography, 2.0)
    for pop_scaled, pop in zip(
        scaled_demography.populations, demography.populations, strict=True
    ):
        assert pop_scaled.initial_size == pop.initial_size * 2.0

    # Vérifie que les tailles de population sont bien mises à l'échelle pour les variations de population hors bottleneck
    change_events = [
        e
        for e in demography.events
        if hasattr(e, "initial_size") and e.initial_size is not None
    ]
    scaled_change_events = [
        e
        for e in scaled_demography.events
        if hasattr(e, "initial_size") and e.initial_size is not None
    ]
    for event_scaled, event in zip(scaled_change_events, change_events, strict=True):
        assert event_scaled.initial_size == event.initial_size * 2.0

    # Vérification que l'original n'est pas modifié
    assert demography.populations[0].initial_size == 50000


def test_rescale_demography_with_migration(header_text):
    for text in ["mig", "smig"]:
        header_text_modified = _check_replace_modification(
            header_text, "t1 split 1 4 2 ra", f"tm1 {text} 1 4 r1\n t1 split 1 4 2 ra"
        )

        scenarios = parse_header_scenarios(header_text_modified)
        scenario2 = next(s for s in scenarios if s.index == 2)

        values = {
            "N1": 1000,
            "N2": 1000,
            "N3": 1000,
            "N4": 1000,
            "tm1": 5,
            "t1": 10,
            "t2": 5000,
            "d3": 30,
            "Nbn3": 200,
            "d4": 20,
            "Nbn4": 300,
            "N34": 60000,
            "t3": 8000,
            "d34": 25,
            "Nbn34": 250,
            "t4": 9000,
            "Na": 40000,
            "ra": 0.1,
            "r1": 0.3,
        }
        factor = 0.4
        demography = build_demography(scenario2, values)
        demography_rescaled = rescale_demography(demography, factor=factor)
        for epoch, epoch_rescaled in zip(
            demography.debug().epochs, demography_rescaled.debug().epochs, strict=True
        ):
            assert np.array_equal(
                epoch.migration_matrix, epoch_rescaled.migration_matrix
            )
        for pop, pop_rescaled in zip(
            demography.populations, demography_rescaled.populations, strict=True
        ):
            assert pop.initial_size * factor == pop_rescaled.initial_size


def test_rescale_demography_with_bottleneck():
    block = """
    scenario 1 [0.16667] (4)
    N1 N2
    0 sample 1
    0 sample 2
    tbn bn 1 p
    tibn ibn 2 s
    t1 merge 1 2
    """

    values = {
        "N1": 1000,
        "N2": 1000,
        "tbn": 10,
        "p": 0.6,
        "tibn": 20,
        "s": 100,
        "t1": 500,
    }
    scenario = parse_scenario_block(block)
    demography = build_demography(scenario, values)
    demography_rescaled = rescale_demography(demography, 0.5)

    for pop, pop_rescaled in zip(
        demography.populations, demography_rescaled.populations, strict=True
    ):
        assert pop.initial_size * 0.5 == pop_rescaled.initial_size

    for event, event_rescaled in zip(
        demography.events, demography_rescaled.events, strict=True
    ):
        assert event == event_rescaled


# (type de locus, ploïdie msprime, facteur de rescale appliqué par le pipeline) à sex ratio 0.5 :
# <A> reste en ploïdie 2 sans rescale (facteur 1, cf. CLAUDE.md), les autres types passent
# en ploïdie 1 avec rescale_demography(coalescence_coefficient(type, 0.5) / 2).
_LOCUS_CASES = [
    ("A", 2, 1.0),
    ("X", 1, coalescence_coefficient("X", 0.5) / 2),
    ("Y", 1, coalescence_coefficient("Y", 0.5) / 2),
    ("M", 1, coalescence_coefficient("M", 0.5) / 2),
]


def _fraction_coalesced_at_bottleneck(block, values, ploidy, factor, time, seed):
    """Fraction de paires de lignées dont la coalescence a lieu exactement à `time`.

    Args:
        block: Bloc de scénario (une seule population, un seul bottleneck).
        values: Valeurs des paramètres du scénario.
        ploidy: Ploïdie passée à msprime (2 pour <A>, 1 sinon).
        factor: Facteur de rescale des tailles (1.0 = pas de rescale).
        time: Date du bottleneck (générations).
        seed: Graine msprime.

    Returns:
        (nombre de paires coalescées à `time`, nombre de réplicats).
    """
    n_replicates = 4000
    demography = build_demography(parse_scenario_block(block), values)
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
    # La date n'est pas rescalée : les coalescences du bottleneck tombent pile à `time`.
    at_bottleneck = np.isclose(tmrca, time)
    return int(at_bottleneck.sum()), n_replicates


@pytest.mark.parametrize("locus_type, ploidy, factor", _LOCUS_CASES)
def test_simple_bottleneck_effect_is_not_rescaled(locus_type, ploidy, factor):
    """La date et la proportion d'un `bn` ne sont jamais rescalées, quel que soit le
    type de locus : P(deux lignées coalescent au bottleneck) = proportion^2,
    à la date exacte du bottleneck, en ploïdie 1 comme en ploïdie 2."""
    block = """
    scenario 1 [1.0] (3)
    N1
    0 sample 1
    tbn bn 1 p
    """
    time, proportion = 10.0, 0.6
    # N très grand : la coalescence "de fond" avant `time` est négligeable (~1e-4).
    values = {"N1": 1e6, "tbn": time, "p": proportion}

    k, n = _fraction_coalesced_at_bottleneck(block, values, ploidy, factor, time, 101)

    result = stats.binomtest(k, n, proportion**2)
    assert result.pvalue > 1e-3, (
        f"<{locus_type}> : {k}/{n} coalescences à t={time}, attendu {proportion**2:.3f}"
    )


@pytest.mark.parametrize("locus_type, ploidy, factor", _LOCUS_CASES)
def test_instantaneous_bottleneck_effect_scales_with_gene_copies(
    locus_type, ploidy, factor
):
    """La force d'un `ibn` n'est jamais rescalée, mais son effet suit le type de locus
    par la taille rescalée : P(coalescence au bottleneck) = 1 - exp(-s / (ploïdie * N'))
    avec N' = N * facteur (vérifié pour msprime 1.4.2). C'est ce qui rend un même
    `strength` plus fort pour <M>/<Y> que pour <A>."""
    block = """
    scenario 1 [1.0] (3)
    N1
    0 sample 1
    tibn ibn 1 s
    """
    time, strength, size = 10.0, 50_000.0, 100_000.0
    values = {"N1": size, "tibn": time, "s": strength}
    expected = 1 - np.exp(-strength / (ploidy * size * factor))

    k, n = _fraction_coalesced_at_bottleneck(block, values, ploidy, factor, time, 202)

    result = stats.binomtest(k, n, expected)
    assert result.pvalue > 1e-3, (
        f"<{locus_type}> : {k}/{n} = {k / n:.3f} coalescences à t={time}, attendu {expected:.3f}"
    )


def _expected_coalescence_time(coal_rate_1, coal_rate_2, m12, m21):
    """E[T] depuis S1 (2 lignées dans 1), S2, D (une dans chaque). Système linéaire."""
    A = np.array(
        [
            [coal_rate_1 + 2 * m12, 0, -2 * m12],
            [0, coal_rate_2 + 2 * m21, -2 * m21],
            [-m21, -m12, m12 + m21],
        ]
    )
    return np.linalg.solve(A, np.ones(3))


def _mean_tmrca(block, values, ploidy, factor, where, n=4000, seed=1):
    dem = build_demography(parse_scenario_block(block), values)
    if factor != 1.0:
        dem = rescale_demography(dem, factor)
    samples = [msprime.SampleSet(1, population=pop, ploidy=1) for pop in where]
    T = np.array(
        [
            ts.first().tmrca(0, 1)
            for ts in msprime.sim_ancestry(
                samples,
                demography=dem,
                ploidy=ploidy,
                sequence_length=1,
                num_replicates=n,
                random_seed=seed,
            )
        ]
    )
    return T.mean(), T.std() / np.sqrt(n)


@pytest.mark.parametrize("locus_type, ploidy, factor", _LOCUS_CASES)
def test_migration_effect(locus_type, ploidy, factor):
    sym = """scenario 1 [1.0] (2)
        N1 N2
        0 sample 1
        0 sample 2
        0 smig 1 2 m
        """
    asym = """scenario 1 [1.0] (2)
        N1 N2
        0 sample 1
        0 sample 2
        0 mig 1 2 m
        """
    n = 4000
    for name, block, N1, N2, m12, m21 in [
        ("SMIG", sym, 1000, 1000, 2.5e-4, 2.5e-4),
        ("MIG 1->2", asym, 1000, 3000, 2.5e-4, 0.0),
    ]:
        vals = {"N1": N1, "N2": N2, "m": m12}
        coal_rate_1, coal_rate_2 = (
            1 / (ploidy * factor * N1),
            1 / (ploidy * factor * N2),
        )
        T1, T2, TD = _expected_coalescence_time(coal_rate_1, coal_rate_2, m12, m21)
        for where, E in [
            (["pop1", "pop1"], T1),
            (["pop2", "pop2"], T2),
            (["pop1", "pop2"], TD),
        ]:
            mu, se = _mean_tmrca(block, vals, ploidy, factor, where, n=n)
            z = (mu - E) / se
            assert abs(z) < 4, (
                f"<{locus_type}> {name} {where}: mesuré {mu:.1f}, oracle {E:.1f}, z = {z:+.2f}"
            )


# États de la chaîne de deux lignées : les deux dans pop1, les deux dans pop2,
# une dans chaque, coalescées (absorbant).
_S1, _S2, _D, _C = range(4)


def _migration_generator(coal_rate_1, coal_rate_2, m12, m21):
    """Générateur Q de la chaîne à 4 états de deux lignées (S1, S2, D, C).

    Q[i, j] = taux de passage de i à j (à rebours), diagonale = -somme de la
    ligne. m12 = taux auquel une lignée de pop1 saute vers pop2 (`t mig 1 2 m`).

    Args:
        coal_rate_1: Taux de coalescence d'une paire dans pop1, 1/(c·N1).
        coal_rate_2: Idem dans pop2.
        m12: Taux de migration d'une lignée de pop1 vers pop2.
        m21: Taux de migration d'une lignée de pop2 vers pop1.

    Returns:
        La matrice 4x4 du générateur.
    """
    Q = np.zeros((4, 4))
    Q[_S1, _C], Q[_S1, _D] = coal_rate_1, 2 * m12
    Q[_S2, _C], Q[_S2, _D] = coal_rate_2, 2 * m21
    Q[_D, _S2], Q[_D, _S1] = m12, m21
    np.fill_diagonal(Q, -Q.sum(axis=1))
    return Q


def _p_coalesced_by(start, t, epochs):
    """P(T <= t) pour deux lignées parties de l'état `start`.

    p(t) = p(0) · expm(Q_0·Δ_0) · expm(Q_1·Δ_1) ··· (équation de Kolmogorov,
    générateur constant par époque). Indépendant de msprime et de bridge/.

    Args:
        start: État de départ (_S1, _S2 ou _D).
        t: Date (générations), dans la dernière époque au plus.
        epochs: Liste de (début, fin, Q), contiguës à partir de 0.

    Returns:
        La probabilité d'avoir coalescé à la date t.
    """
    p = np.zeros(4)
    p[start] = 1.0
    for begin, end, Q in epochs:
        if t <= begin:
            break
        p = p @ expm(Q * (min(t, end) - begin))
    return p[_C]


def _simulate_tmrca(block, values, ploidy, factor, where, n=4000, seed=1):
    """Simule n paires de lignées (une par population de `where`) et renvoie
    leurs TMRCA (générations), via parse -> build -> rescale -> msprime."""
    dem = build_demography(parse_scenario_block(block), values)
    if factor != 1.0:
        dem = rescale_demography(dem, factor)
    samples = [msprime.SampleSet(1, population=pop, ploidy=1) for pop in where]
    return np.array(
        [
            ts.first().tmrca(0, 1)
            for ts in msprime.sim_ancestry(
                samples,
                demography=dem,
                ploidy=ploidy,
                sequence_length=1,
                num_replicates=n,
                random_seed=seed,
            )
        ]
    )


@pytest.mark.parametrize("locus_type, ploidy, factor", _LOCUS_CASES)
@pytest.mark.parametrize("keyword, N1, N2", [("smig", 1000, 1000), ("mig", 1000, 3000)])
def test_migration_epochs_effect(keyword, N1, N2, locus_type, ploidy, factor):
    """Une migration qui commence à t1 et s'arrête à t2 agit sur [t1, t2) seulement.

    Oracle : chaîne à 4 états (S1, S2, D, C), générateur constant par époque
    ([0, t1) sans migration, [t1, t2) avec, [t2, t3) sans), P(T <= t) par
    exponentielle de matrice ; valable jusqu'au merge t3 (au-delà, tout est
    dans pop1). Dates de contrôle t1, t2, t3 : la paire inter-population ne peut
    pas coalescer avant t1 (P = 0, donc `k == 0` exigé, pas de binomtest).
    Puissance (n = 4000) : "début ignoré" et "arrêt ignoré" sont vus par la
    paire (pop1, pop2) dans tous les cas (>= 7σ pour l'arrêt) ; en `mig 1 2`
    la paire (pop2, pop2) est aveugle aux époques (une lignée de pop2 ne part
    jamais), c'est attendu."""
    block = f"""scenario 1 [1.0] (3)
    N1 N2
    0 sample 1
    0 sample 2
    t1 {keyword} 1 2 m
    t2 {keyword} 1 2 0
    t3 merge 1 2
    """
    t1, t2, t3, m = 200.0, 1200.0, 3000.0, 1e-3
    values = {"N1": N1, "N2": N2, "m": m, "t1": t1, "t2": t2, "t3": t3}
    m12, m21 = m, (m if keyword == "smig" else 0.0)
    coal_rate_1 = 1 / (ploidy * factor * N1)
    coal_rate_2 = 1 / (ploidy * factor * N2)
    no_migration = _migration_generator(coal_rate_1, coal_rate_2, 0.0, 0.0)
    migration = _migration_generator(coal_rate_1, coal_rate_2, m12, m21)
    epochs = [(0.0, t1, no_migration), (t1, t2, migration), (t2, t3, no_migration)]

    for where, start in [
        (["pop1", "pop1"], _S1),
        (["pop2", "pop2"], _S2),
        (["pop1", "pop2"], _D),
    ]:
        tmrca = _simulate_tmrca(block, values, ploidy, factor, where)
        for t in (t1, t2, t3):
            k, n = int((tmrca <= t).sum()), len(tmrca)
            expected = _p_coalesced_by(start, t, epochs)
            label = f"<{locus_type}> {keyword} {where} t={t:.0f}"
            if expected < 1e-12:  # expm peut laisser un résidu numérique au lieu de 0
                assert k == 0, f"{label}: {k}/{n} coalescences, impossible avant t1"
                continue
            pvalue = stats.binomtest(k, n, expected).pvalue
            assert pvalue > 1e-3, (
                f"{label}: {k}/{n} = {k / n:.3f}, oracle {expected:.3f}, p = {pvalue:.1e}"
            )


@pytest.mark.parametrize(
    "keyword, N1, N2,sym", [("smig", 1000, 1000, True), ("mig", 1000, 3000, False)]
)
def test_migration_effect_on_VAR_DM2(keyword, N1, N2, sym):
    """
    oracle E[VAR]=µ.T1 et E[DM2]=µ[2TD-(1-1/n1)T1-(1-1/n2)T2] sous SMM ; VAR est aveugle à m sous smig, d'où DM2
    """
    mu = 5e-4
    n_ind = 5  # 5 diploïdes par pop -> 10 copies
    n_replicates = 4000
    root = np.zeros(201)
    root[100] = 1.0
    model = msprime.SMM(lo=0, hi=200, root_distribution=root)
    block = f"""
        scenario 1 [1.0] (2)
        N1 N2
        0 sample 1
        0 sample 2
        0 {keyword} 1 2 m
        """

    m = 2.5e-4
    dem = build_demography(parse_scenario_block(block), {"N1": N1, "N2": N2, "m": m})
    reps = msprime.sim_ancestry(
        samples={"pop1": n_ind, "pop2": n_ind},
        demography=dem,
        ploidy=2,
        sequence_length=1,
        num_replicates=n_replicates,
        random_seed=7,
    )
    var1, var2, dm2 = [], [], []
    for i, t in enumerate(reps):
        t = msprime.sim_mutations(t, rate=mu, model=model, random_seed=i + 1)
        v = compute_VAR([t], sample_names=["pop1", "pop2"], list_motif_sizes=[1])
        var1.append(v["pop1"])
        var2.append(v["pop2"])
        dm2.append(
            compute_DM2([t], sample_names=["pop1", "pop2"], list_motif_sizes=[1])["1.2"]
        )
    T1, T2, TD = _expected_coalescence_time(
        1 / (2 * N1), 1 / (2 * N2), m, m if sym else 0
    )
    n1 = n2 = 2 * n_ind
    E = {
        "VAR1": mu * T1,
        "VAR2": mu * T2,
        "DM2": mu * (2 * TD - (1 - 1 / n1) * T1 - (1 - 1 / n2) * T2),
    }
    for name, x in [("VAR1", var1), ("VAR2", var2), ("DM2", dm2)]:
        x = np.array(x)
        z = (x.mean() - E[name]) / _se_mean(x)
        assert abs(z) < 4, (
            f"{keyword} {name}: {x.mean():.3f} vs {E[name]:.3f}, z={z:.2f}"
        )


@pytest.mark.parametrize("keyword", ["smig", "mig"])
def test_migration_effect_on_FST(keyword):
    """
    On teste l'effet que FST est décroissante en m
    """
    N1 = 1000
    N2 = 1000
    mu = 5e-4
    n_ind = 5  # 5 diploïdes par pop -> 10 copies
    batch_size = 50
    n_replicates = 1000
    root = np.zeros(201)
    root[100] = 1.0
    model = msprime.SMM(lo=0, hi=200, root_distribution=root)
    block = f"""
        scenario 1 [1.0] (2)
        N1 N2
        0 sample 1
        0 sample 2
        0 {keyword} 1 2 m
        """
    mean_fst = {}
    se_fst = {}
    list_m = [1e-4, 1e-3, 1e-2]
    for m in list_m:
        dem = build_demography(
            parse_scenario_block(block), {"N1": N1, "N2": N2, "m": m}
        )
        reps = msprime.sim_ancestry(
            samples={"pop1": n_ind, "pop2": n_ind},
            demography=dem,
            ploidy=2,
            sequence_length=1,
            num_replicates=n_replicates,
            random_seed=7,
        )
        trees = [
            msprime.sim_mutations(t, rate=mu, model=model, random_seed=i + 1)
            for i, t in enumerate(reps)
        ]
        fst = [
            compute_FST(trees[k : k + batch_size], sample_names=["pop1", "pop2"])["1.2"]
            for k in range(0, n_replicates, batch_size)
        ]
        mean_fst[m] = np.mean(fst)
        se_fst[m] = np.std(fst, ddof=1) / np.sqrt(len(fst))
    for m_petit, m_grand in zip(list_m, list_m[1:], strict=False):
        z = (mean_fst[m_petit] - mean_fst[m_grand]) / np.sqrt(
            se_fst[m_petit] ** 2 + se_fst[m_grand] ** 2
        )
        assert z > 4, (
            f"{keyword}: m {m_petit:g} -> {m_grand:g}, FST {mean_fst[m_petit]:.3f} -> {mean_fst[m_grand]:.3f}, z={z:.1f}"
        )


# Tests d'effet des bottlenecks


def test_bottleneck_effect_on_NAL_HET():
    """Un `ibn` récent fait chuter NAL plus que HET (catégorie B, sens seulement).

    Témoin sans bottleneck : HET contrôlée contre Ohta et Kimura (1973),
    1 - 1/sqrt(1 + 2θ). Effet : r_HET - r_NAL > 4 erreurs-types (méthode delta),
    r = moyenne avec / moyenne sans bottleneck. Seulement `ibn` à θ fort (θ = 40) :
    à θ faible, ou pour `bn` (fusion multiple), la direction s'inverse.
    """
    N1 = 1000
    mu = 1e-2  # Il nous faut un theta = 2*ploidy*factor*Ne*mu = 4*Ne*mu dans notre cas
    n_ind = 15  # 15 diploïdes par pop -> 30 copies
    n_replicates = 1000
    root = np.zeros(201)
    root[100] = 1.0
    model = msprime.SMM(lo=0, hi=200, root_distribution=root)
    results = {}
    batch_size = 50
    for label, event in [("temoin", ""), ("ibn", "20 ibn 1 1000")]:
        block = f"""
            scenario 1 [1.0] (1)
            N1
            0 sample 1
            {event}
            """
        dem = build_demography(parse_scenario_block(block), {"N1": N1})
        reps = msprime.sim_ancestry(
            samples={"pop1": n_ind},
            demography=dem,
            ploidy=2,
            sequence_length=1,
            num_replicates=n_replicates,
            random_seed=7,
        )
        trees = [
            msprime.sim_mutations(t, rate=mu, model=model, random_seed=i + 1)
            for i, t in enumerate(reps)
        ]
        nal = [
            compute_NAL(trees[k : k + batch_size], sample_names=["pop1"])["pop1"]
            for k in range(0, n_replicates, batch_size)
        ]
        het = [
            compute_HET(trees[k : k + batch_size], sample_names=["pop1"])["pop1"]
            for k in range(0, n_replicates, batch_size)
        ]
        results[label] = (np.array(nal), np.array(het))

    # 1. Contrôle de HET du témoin contre la formule de Ohta et Kimura
    nal0, het0 = results["temoin"]
    theta = 4 * N1 * mu
    expected = 1 - 1 / np.sqrt(1 + 2 * theta)
    z = (het0.mean() - expected) / _se_mean(het0)
    assert abs(z) < 4, f"HET témoin {het0.mean():.4f} vs {expected:.4f}, z={z:.2f}"

    # 2. Les deux rapports avec et sans btn
    nal1, het1 = results["ibn"]
    r_nal = nal1.mean() / nal0.mean()  # environ 0.5 : NAL divisé par 2
    r_het = het1.mean() / het0.mean()  # environ 0.73 : HET perd 27%
    assert r_het > r_nal, f"r_nal={r_nal:.3f}, r_het={r_het:.3f}, z={z:.1f}"

    # 3.Est-ce que r_het - r_nal dépasse le bruit ?
    # Utilisation de la delta_méthode se(a/b) = (A/B).sqrt((se_a/A)**2 + (se_b/B)**2) avec g(a,b) = a/b, a avec btn, b sans btn. Pas tout à fait
    # indépendant mais ok ici
    se_r_nal = r_nal * np.sqrt(
        (_se_mean(nal1) / nal1.mean()) ** 2 + (_se_mean(nal0) / nal0.mean()) ** 2
    )
    se_r_het = r_het * np.sqrt(
        (_se_mean(het1) / het1.mean()) ** 2 + (_se_mean(het0) / het0.mean()) ** 2
    )
    z = (r_het - r_nal) / np.sqrt(se_r_het**2 + se_r_nal**2)
    assert z > 4


@pytest.mark.slow
@pytest.mark.parametrize("keyword,valeur", [("bn", 0.6), ("ibn", 1500)])
@pytest.mark.parametrize("locus_type, ploidy, factor", _LOCUS_CASES)
def test_bottleneck_effect_on_VAR(keyword, valeur, locus_type, ploidy, factor):
    """VAR MicroSat (SMM) contre l'oracle E[T] d'un bottleneck (catégorie A).

    pop1 subit le bottleneck à t : E[VAR] = μ·c·N·(1 - q·e^(-t/(c·N))), avec
    q = p² (`bn`) ou 1 - e^(-s/(c·N)) (`ibn`), c = ploïdie × facteur.
    pop2 sert de témoin : E[VAR] = μ·c·N. Le merge tardif ne change rien
    (même taille, après t). |z| < 4 erreurs-types sur 4000 loci.
    """
    t = 200
    block = f"""
        scenario 1 [1.0] (2)
        N N
        0 sample 1
        0 sample 2
        {t} {keyword} 1 {valeur}
        5000 merge 1 2
    """
    N = 1000
    mu = 1e-2
    n_replicates = 4000
    populations = ["pop1", "pop2"]
    values = {"N": N, "valeur": valeur}
    root = np.zeros(201)
    root[100] = 1.0
    model = msprime.SMM(lo=0, hi=200, root_distribution=root)
    dem = build_demography(parse_scenario_block(block), values)
    if factor != 1.0:
        dem = rescale_demography(dem, factor)
    samples = [msprime.SampleSet(10, population=pop, ploidy=1) for pop in populations]
    results = msprime.sim_ancestry(
        samples,
        demography=dem,
        ploidy=ploidy,
        sequence_length=1,
        num_replicates=n_replicates,
        random_seed=3,
    )

    trees = [
        msprime.sim_mutations(t, rate=mu, model=model, random_seed=i + 1)
        for i, t in enumerate(results)
    ]

    var = [
        compute_VAR([ts], sample_names=["pop1", "pop2"], list_motif_sizes=[1])
        for ts in trees
    ]
    var1 = np.array([v["pop1"] for v in var])
    var2 = np.array([v["pop2"] for v in var])
    c = ploidy * factor
    q = valeur**2 if keyword == "bn" else 1 - np.exp(-valeur / (c * N))
    expected = {"pop1": mu * c * N * (1 - q * np.exp(-t / (c * N))), "pop2": mu * c * N}

    for pop, x in [("pop1", var1), ("pop2", var2)]:
        z = (x.mean() - expected[pop]) / _se_mean(x)
        assert abs(z) < 4, (
            f"{keyword} <{locus_type}> {pop}: {x.mean():.3f} vs {expected[pop]:.3f}, z={z:.2f}"
        )
