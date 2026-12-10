"""Vérifie que scenario_parser produit, sur le vrai header.txt du dataset
human, exactement les événements qu'on a décortiqués à la main avec le mentor
(voir notes/exploration.md) pour les scénarios 1, 2 et 4."""

from dataclasses import dataclass

import pytest

from bridge.header_dataclasses import (
    BottleneckEvent,
    MergeEvent,
    MigrationEvent,
    SampleEvent,
    Scenario,
    SplitEvent,
    VarNeEvent,
    VarNeLogEvent,
)
from bridge.scenario_parser import (
    _check_existing_populations,
    _parse_event_line,
    check_scenario_logic,
    parse_header_scenarios,
    parse_scenario_block,
    split_scenario_blocks,
)
from tests.conftest import REFERENCE_DIR


def test_unimplemented_scenarios_are_skipped_with_warning(header_text):
    """Les scénarios 2,3,5,6 utilisent 'split' (pas encore implémenté) :
    ils doivent être ignorés avec un avertissement, pas faire planter le
    parsing des autres scénarios.
    """
    # with pytest.warns(UserWarning, match="split"):
    scenarios = parse_header_scenarios(header_text)

    # Scénarios gérables aujourd'hui : 1 (merge/varNe) et 4 (idem,
    # numérotation t11..t44). Les 4 autres utilisent split -> ignorés.
    found_indices = {s.index for s in scenarios}
    assert found_indices == {1, 2, 3, 4, 5, 6}


def test_scenario1_metadata(header_text):
    scenarios = parse_header_scenarios(header_text)
    scenario1 = scenarios[0]
    assert scenario1.index == 1
    assert scenario1.weight == pytest.approx(0.16667)
    assert scenario1.initial_pop_size_exprs == ["N1", "N2", "N3", "N4"]


def test_scenario1_events(header_text):
    scenarios = parse_header_scenarios(header_text)
    scenario1 = scenarios[0]

    expected = [
        SampleEvent(time_expr="0", pop=1),
        SampleEvent(time_expr="0", pop=2),
        SampleEvent(time_expr="0", pop=3),
        SampleEvent(time_expr="0", pop=4),
        MergeEvent(time_expr="t1", ancestral_pop=2, derived_pop=1),
        VarNeEvent(time_expr="t2-d3", pop=3, new_size_expr="Nbn3"),
        VarNeEvent(time_expr="t2-d4", pop=4, new_size_expr="Nbn4"),
        MergeEvent(time_expr="t2", ancestral_pop=3, derived_pop=4),
        VarNeEvent(time_expr="t2", pop=3, new_size_expr="N34"),
        VarNeEvent(time_expr="t3-d34", pop=3, new_size_expr="Nbn34"),
        MergeEvent(time_expr="t3", ancestral_pop=2, derived_pop=3),
        VarNeEvent(time_expr="t4", pop=2, new_size_expr="Na"),
    ]

    assert scenario1.events == expected


def test_scenario4_events(header_text):
    scenarios = parse_header_scenarios(header_text)
    scenario4 = next(s for s in scenarios if s.index == 4)

    expected = [
        SampleEvent(time_expr="0", pop=1),
        SampleEvent(time_expr="0", pop=2),
        SampleEvent(time_expr="0", pop=3),
        SampleEvent(time_expr="0", pop=4),
        MergeEvent(time_expr="t11", ancestral_pop=2, derived_pop=1),
        VarNeEvent(time_expr="t22-d3", pop=3, new_size_expr="Nbn3"),
        MergeEvent(time_expr="t22", ancestral_pop=2, derived_pop=3),
        VarNeEvent(time_expr="t33-d4", pop=4, new_size_expr="Nbn4"),
        MergeEvent(time_expr="t33", ancestral_pop=2, derived_pop=4),
        VarNeEvent(time_expr="t44", pop=2, new_size_expr="Na"),
    ]

    assert scenario4.events == expected


def test_scenario2_events(header_text):
    """Vérifie qu'un événement 'split' (admixture) est correctement interprété
    : 't1 split 1 4 2 ra' -> pop 1 disparaît, chaque lignée part vers pop 4
    avec probabilité 'ra', sinon vers pop 2 -- sémantique vérifiée contre
    history.cpp/particuleC.cpp (voir docstring de SplitEvent)."""
    scenarios = parse_header_scenarios(header_text)
    scenario2 = next(s for s in scenarios if s.index == 2)

    assert scenario2.events[4] == SplitEvent(
        time_expr="t1",
        derived_pop=1,
        ancestral_pops=[4, 2],
        admixture_rates=["ra"],
    )


# Tests sur _parse_event_line
params = [
    ("0", "Ligne d'événement mal formée :"),
    ("0 sample", "Il faut un et un seul argument : 'population'"),
    ("0 sample 1 30", "Il faut un et un seul argument : 'population'"),
    ("0 sample a", "La population concernée doit être un entier."),
    ("0 merge", "Il faut deux arguments :"),
    ("0 merge 1 a", "Les populations concernées doivent être des entiers."),
    ("0 merge a 1", "Les populations concernées doivent être des entiers."),
    ("0 varne", "Il faut deux arguments :"),
    ("0 varne a b", "La population concernée doit être un entier."),
    ("t1 split 5 1 2 3 r1", "SplitEvent mal formé"),
    (
        "t1 split 5 1",
        "Au moins deux populations ancestrales sont attendues pour un événement split",
    ),
    ("t1 split 5 a 2 3 r1 r2", "SplitEvent mal formé"),
    ("t1 mig 0 1 2 m01", "MigrationEvent mal formé : 't1 mig 0 1 2 m01'"),
    ("t1 mig pop0 1 m01", "Les populations concernées"),
    ("t1 smig 0 1 2 m01", "MigrationEvent mal formé : 't1 smig 0 1 2 m01'"),
    ("t1 smig pop0 1 m01", "Les populations concernées"),
    ("t1 bn 0 1 pbn", "BottleneckEvent mal formé : 't1 bn 0 1 pbn'"),
    ("t1 ibn 0 1 pbn", "BottleneckEvent mal formé : 't1 ibn 0 1 pbn'"),
    ("t1 bn pop0 pbn", "La population concernée doit être un entier."),
    ("t1 ibn pop0 pbn", "La population concernée doit être un entier."),
    (
        "t1 varnelog 0 NF1",
        "VarNeLogEvent mal formé : 't1 varnelog 0 NF1'. Il faut trois arguments",
    ),
    ("t1 varnelog pop0 NF1 r1", "VarNeLogEvent mal formé : 't1 varnelog pop0 NF1 r1'."),
]


@pytest.mark.parametrize("line,message", params)
def test_parse_event_line_with_wrong_line(line, message):
    line = line
    with pytest.raises(ValueError, match=message):
        _parse_event_line(line)


def test_parse_event_line_with_not_implemented_action():
    line = "t1 coucou pop0 NF1 r1"
    with pytest.raises(NotImplementedError, match="Action 'coucou'"):
        _parse_event_line(line)


def test_parse_event_line_three_population_split():
    line = "t1 split 5 1 2 3 r1 r2"
    event = _parse_event_line(line)
    assert isinstance(event, SplitEvent)
    assert event.time_expr == "t1"
    assert event.derived_pop == 5
    assert event.ancestral_pops == [1, 2, 3]
    assert event.admixture_rates == ["r1", "r2"]


# Tests pour les événements migration (mig/smig)
def test_parse_event_line_with_mig():
    line1 = "t1 mig 0 1 m01"
    event = _parse_event_line(line1)
    assert isinstance(event, MigrationEvent)
    assert event.dest == 1
    assert event.source == 0
    assert not event.symmetric
    assert event.migration_rate == "m01"

    line2 = "t1 smig 0 1 m01"
    event = _parse_event_line(line2)
    assert isinstance(event, MigrationEvent)
    assert event.symmetric


# Tests pour les événements bottleneck (bn/ibn):
def test_parse_event_line_with_btn():
    line1 = "t1 bn 0 pbn"
    event = _parse_event_line(line1)
    assert isinstance(event, BottleneckEvent)
    assert event.pop == 0
    assert not event.instantaneous
    assert event.strength is None
    assert event.proportion == "pbn"

    line2 = "t1 ibn 0 sbn"
    event = _parse_event_line(line2)
    assert isinstance(event, BottleneckEvent)
    assert event.pop == 0
    assert event.instantaneous
    assert event.strength == "sbn"
    assert event.proportion is None


# Tests pour les événènemets varnelog :
def test_parse_event_line_with_varnelog():
    line1 = "t1 varnelog 0 NF1 r1"
    event = _parse_event_line(line1)
    assert isinstance(event, VarNeLogEvent)
    assert event.pop == 0
    assert event.time_expr == "t1"
    assert event.founder_size_expr == "NF1"
    assert event.growth_rate == "r1"


# Tests sur split_scenario_block :
def test_split_scenario_blocks(header_text_te1):
    """Vérifie que le parser de scénarios découpe correctement le bloc header
    en sous-blocs par scénario, même si les scénarios sont séparés par des
    lignes vides ou des commentaires."""
    results = split_scenario_blocks(header_text_te1)
    assert len(results) == 2


# Tests sur parse_header_scenarios
def test_parse_header_scenarios(header_text_te1):
    results = parse_header_scenarios(header_text_te1)
    assert len(results) == 2


def test_parse_header_scenario_with_wrong_key_word():
    header_text = """
    human_snp_all22chr_maf5.snp
    21 parameters and 130 summary statistics

    3 scenarios: 2 2 2 
    scenario 1 [0.16667] (1)
    N1
    0 sample 1
    scenario 2 [0.16667] (1)
    N1
    0 toto 1
    scenario 3 [0.16667] (1)
    N1
    0 sample 1
    """

    with pytest.warns(UserWarning, match="Bloc"):
        parse_header_scenarios(header_text)


def test_parse_header_scenarios_with_wrong_split_format(header_text):
    # Ajout d'un scénario avec un split mal formé pour voir
    # si la garde fonctionne dans _parse_header_scenario
    header_text_with_wrong_split = header_text.replace(
        "t11 split 1 3 2 ra", "t11 split 1 3 2"
    )
    with pytest.raises(ValueError, match="SplitEvent mal formé"):
        parse_header_scenarios(header_text_with_wrong_split)


# tests sur l'existence de populations


@dataclass
class FakeEvent:
    """Type d'événement absent de _POP_FIELDS_BY_EVENT."""

    time_expr: str
    pop: int


params = [
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[SampleEvent(time_expr="t", pop=0)],
        ),
        ValueError,
        "La population 0",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[SampleEvent(time_expr="t", pop=5)],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[MergeEvent(time_expr="t", ancestral_pop=5, derived_pop=2)],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[MergeEvent(time_expr="t", ancestral_pop=2, derived_pop=5)],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                SplitEvent(
                    time_expr="t",
                    derived_pop=5,
                    ancestral_pops=[1, 2],
                    admixture_rates=[0.2],
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                SplitEvent(
                    time_expr="t",
                    derived_pop=1,
                    ancestral_pops=[2, 5],
                    admixture_rates=[0.2],
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                MigrationEvent(
                    time_expr="t", symmetric=True, source=1, dest=5, migration_rate="r"
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                MigrationEvent(
                    time_expr="t", symmetric=True, source=5, dest=1, migration_rate="r"
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                BottleneckEvent(
                    time_expr="t",
                    pop=5,
                    instantaneous=False,
                    proportion=0.2,
                    strength=None,
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[VarNeEvent(time_expr="t", pop=5, new_size_expr="t1")],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[
                VarNeLogEvent(
                    time_expr="t", pop=5, founder_size_expr="NS", growth_rate="ra"
                )
            ],
        ),
        ValueError,
        "La population 5",
    ),
    (
        Scenario(
            index=1,
            weight=1,
            initial_pop_size_exprs=["N1", "N2", "N3", "N4"],
            events=[FakeEvent(time_expr="t", pop=2)],
        ),
        TypeError,
        "FakeEvent absent de",
    ),
]


@pytest.mark.parametrize("scenario,ErrorType,message", params)
def test_check_existing_populations(scenario, ErrorType, message):
    n_pop = len(scenario.initial_pop_size_exprs)
    with pytest.raises(ErrorType, match=message):
        _check_existing_populations(scenario, n_pop)


def test_check_scenario_logic():
    for directory in REFERENCE_DIR.iterdir():
        if directory.is_dir():
            path_header = directory / "headerRF.txt"
            header_text = path_header.read_text()
            scenarios = parse_header_scenarios(header_text)
            for s in scenarios:
                assert check_scenario_logic(s) is None


def test_check_scenario_logic_with_two_varne():
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 varne 2 N5
        t2 varne 2 N6
        t3  merge 1 2
        """
    scenario = parse_scenario_block(block)
    assert check_scenario_logic(scenario) is None


def test_check_scenario_logic_with_wrong_merge():
    # Pop dérivée non présentes dans le sampling
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 merge 2 3
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="La population dérivée 3"):
        check_scenario_logic(scenario)

    # pop dérivée = pop_ancestrale
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 merge 2 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(
        ValueError, match="Les populations ancestrale et dérivée de l'évènement"
    ):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_wrong_varne():
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 varne 3 Na
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="n'est pas échantillonnée"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_valid_varnelog():
    """Vérifie que le scénario avec le varnelog passe bien en inversant bien les
    lignes de fodation du varnelog et le merge de la population dérivée.
    """
    # AVec un merge après le varnelog
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t2  merge 1 2
        t2  VARNELOG 2 NF r 
        """
    scenario = parse_scenario_block(block)
    assert check_scenario_logic(scenario) is None

    # Avec un split après le varnelog
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        0 sample 3
        t2  split 2 1 3 ra
        t2  VARNELOG 2 NF r
        t3 merge 1 3
        """
    scenario = parse_scenario_block(block)
    assert check_scenario_logic(scenario) is None


def test_check_scenario_logic_varnelog_time_differs_from_foundation():
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 3
        t1  VARNELOG 2 NF r 
        t2  merge 1 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="La population 2 est fondée à t1"):
        check_scenario_logic(scenario)

    # Avec des valeurs numériques
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 3
        30  VARNELOG 2 NF r 
        60  merge 1 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="La population 2 est fondée à 30"):
        check_scenario_logic(scenario)


params = [
    (
        """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t2  VARNELOG 2 NF r 
        t2  merge 2 1
        """,
        "La population 2 doit être fondée plus tard",
    ),
    (
        """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1  VARNELOG 2 NF r 
        """,
        "La population 2 doit être fondée plus tard",
    ),
]


@pytest.mark.parametrize("block,message", params)
def test_check_scenario_logic_varnelog_population_not_derived(block, message):
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match=message):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_varne_before_varnelog_foundation():
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t2  VARNELOG 2 NF r
        t1b varne 2 N5 
        t2  merge 1 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Un VARNE/VARNELOG de la population 2"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_varnelog_before_varnelog_foundation():
    block = """
        scenario 1 [0.16667] (5)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1  VARNELOG 2 NF r
        t1b varnelog 2 N5 r1
        t2  merge 1 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Un VARNE/VARNELOG de la population 2"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_wrong_bottleneck():
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 bn 3 Na
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="n'est pas échantillonnée"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_wrong_split():
    # Pop dérivée non échantillonnée
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 split 3 4 2 ra
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="La population dérivée 3"):
        check_scenario_logic(scenario)

    # Pop ancestrales égales
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 split 1 4 4 ra
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Les populations ancestrales"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_wrong_mig():
    # Source non échantillonnée
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 mig 3 2 ra
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Les populations source et dérivé"):
        check_scenario_logic(scenario)

    # source = dest
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        t1 mig 1 1 ra
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Populations source et dérivé"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_with_wrong_final_ancestral_pop():
    # Pop dérivée non échantillonnée
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        0 sample 1
        0 sample 2
        0 sample 3
        0 sample 4
        t1 merge 1 2
        t2 merge 3 4
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Nombre de populations ancestrales :"):
        check_scenario_logic(scenario)


def test_check_scenario_logic_without_sample():
    block = """
        scenario 1 [0.16667] (4)
        N1 N2 N3 N4
        t1 merge 1 2
        """
    scenario = parse_scenario_block(block)
    with pytest.raises(ValueError, match="Aucune population n'est échantillonnée."):
        check_scenario_logic(scenario)
