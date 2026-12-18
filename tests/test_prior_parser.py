"""Vérifie prior_parser : extraction des priors et contraintes d'ordre depuis
header.txt, et la règle de filtrage des priors quasi-constants."""

import pytest
from conftest import _check_replace_modification

from bridge.header_dataclasses import DirichletPrior, GroupPrior, OrderConstraint, Prior
from bridge.prior_parser import (
    get_parameter_used_by_model,
    is_constant_prior,
    parameter_names_of,
    parse_group_priors,
    parse_priors,
)


def test_parse_priors_and_constraints(header_text_human):
    priors, constraints = parse_priors(header_text_human)

    assert len(priors) == 21
    assert len(constraints) == 4

    priors_by_name = {p.name: p for p in priors}
    assert priors_by_name["N1"].category == "N"
    assert priors_by_name["N1"].law == "UN"
    assert (priors_by_name["N1"].min, priors_by_name["N1"].max) == (1000.0, 100000.0)

    assert priors_by_name["t1"].category == "T"
    assert (priors_by_name["t1"].min, priors_by_name["t1"].max) == (1.0, 30.0)

    assert OrderConstraint(param1="t4", operator=">", param2="t3") in constraints
    assert OrderConstraint(param1="t3", operator=">", param2="t2") in constraints
    assert OrderConstraint(param1="t44", operator=">", param2="t33") in constraints
    assert OrderConstraint(param1="t44", operator=">", param2="t22") in constraints


def test_parse_priors_with_invalid_category(header_text_human):
    # min > max
    new_header = _check_replace_modification(
        header_text_human,
        "N1 N UN[1000.0,100000.0,0.0,0.0]",
        "N1 H UN[100000.0,1000.0,0.0,0.0]",
    )

    with pytest.raises(
        NotImplementedError,
        match="Catégorie de prior non implémentée ou incorrecte : 'H'",
    ):
        parse_priors(new_header)


def test_parse_priors_with_dirichlet_two_parameters(header_text_human):
    new_header = _check_replace_modification(
        header_text_human, "ra A UN[0.05,0.95,0.0,0.0]", "ra A DI[0.05,0.95,0.0,0.0]"
    )
    priors, _ = parse_priors(new_header)

    dirichlet_priors = next(p for p in priors if isinstance(p, DirichletPrior))

    assert dirichlet_priors.names == ["ra"]
    assert dirichlet_priors.category == "A"
    assert dirichlet_priors.min == 0.05
    assert dirichlet_priors.max == 0.95


def test_parse_priors_with_dirichlet_three_parameters(header_text_human):
    new_header = _check_replace_modification(
        header_text_human, "t1 split 1 4 2 ra", "t1 split 1 4 2 3 ra rb"
    )
    # insertion de ra,rb A DI[0.05,0.95,0.0,0.0]
    new_header = _check_replace_modification(
        new_header, "ra A UN[0.05,0.95,0.0,0.0]", "ra,rb A DI[0.05,0.95,0.0,0.0]"
    )
    priors, _ = parse_priors(new_header)

    dirichlet_priors = next(p for p in priors if isinstance(p, DirichletPrior))

    assert dirichlet_priors.names == ["ra", "rb"]
    assert dirichlet_priors.category == "A"
    assert dirichlet_priors.min == 0.05
    assert dirichlet_priors.max == 0.95


@pytest.mark.parametrize(
    "new,match",
    [
        pytest.param(
            "ra A DI[0.6,0.95,0.0,0.0]",
            "Domaine vide ou réduit à un point",
            id="borne_min",
        ),
        pytest.param(
            "ra A DI[0.5,0.95,0.0,0.0]",
            "Domaine vide ou réduit à un point",
            id="borne_min_bis",
        ),
        pytest.param(
            "ra A DI[0.05,0.25,0.0,0.0]",
            "Les parts ne peuvent sommer à 1 avec la borne max",
            id="borne_max",
        ),
        pytest.param(
            "ra A DI[0.05,0.5,0.0,0.0]",
            "Les parts ne peuvent sommer à 1 avec la borne max",
            id="borne_max_bis",
        ),
        pytest.param(
            "ra A DI[0.5,0.5,0.0,0.0]",
            "Domaine vide ou réduit à un point avec",
            id="min=max",
        ),
        pytest.param(
            "ra T DI[0.05,0.25,0.0,0.0]", "Le prior DI ne supporte", id="wrong_type"
        ),
        pytest.param(
            "ra,ra A DI[0.05,0.95,0.0,0.0]",
            "Un même nom apparaît plusieurs fois dans",
            id="same_name",
        ),
        pytest.param(
            "ra,rb A DI[0.05,0.95,0.0,0.0]\nra A UN[0.05,0.95,0.0,0.0]",
            "Les noms de priors classiques et de Dirichlet DI",
            id="name_both_classic_and_dirichlet",
        ),
    ],
)
def test_parse_priors_with_invalid_dirichlet(header_text_human, new, match):
    old = "ra A UN[0.05,0.95,0.0,0.0]"
    new_header = _check_replace_modification(header_text_human, old, new)
    assert new_header != header_text_human
    with pytest.raises(ValueError, match=match):
        parse_priors(new_header)


def test_parse_priors_no_draw_until(header_text_te1):
    """Vérifie le parsing de la section 'historical parameters priors' de
    toy_example1, qui n'a pas de section 'DRAW UNTIL'."""
    priors, constraints = parse_priors(header_text_te1)

    assert len(priors) == 3
    assert constraints == []


def test_parameter_names_of(header_text_human):
    new_header = _check_replace_modification(
        header_text_human, "ra A UN[0.05,0.95,0.0,0.0]", "ra,rb A DI[0.05,0.95,0.0,0.0]"
    )
    priors, _ = parse_priors(new_header)
    parameter_names = parameter_names_of(priors)
    assert list(parameter_names.keys()) == [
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
        "ra",
        "rb",
        "t11",
        "t22",
        "t33",
        "t44",
    ]
    assert parameter_names["ra"] is parameter_names["rb"]


def test_parse_group_priors(header_text_te2):
    group_priors = parse_group_priors(header_text_te2)
    assert len(group_priors) == 3
    assert group_priors["G1"][0].name == "MEANMU"
    assert group_priors["G1"][0].law == "UN"
    assert group_priors["G3"][-1].p_fixe == 10
    assert group_priors["G3"][-1].gams == 2
    assert group_priors["G3"][-1].model is True


@pytest.mark.parametrize(
    "old,new,match",
    [
        pytest.param(
            "MODEL K2P 10 2.00\ngroup G3",
            "MODLE K2P 10 2.00\ngroup G3",
            "Ligne de modèle de la section",
            id="wrong_model_name",
        ),
        pytest.param(
            "MODEL K2P 10 2.00\ngroup G3",
            "MODEL\ngroup G3",
            "Ligne de modèle de la section group priors",
            id="no_model_params",
        ),
        pytest.param(
            "MODEL K2P 10 2.00\ngroup G3",
            "MODEL K2P 10\ngroup G3",
            "malformée",
            id="miss_param",
        ),
        pytest.param(
            "MODEL K2P 10 2.00\ngroup G3",
            "MODEL K2P x 2.00\ngroup G3",
            "malformée",
            id="param_invalid",
        ),
    ],
)
def test_parse_group_priors_model_error(header_text_te2, old, new, match):
    """Vérifie que parse_group_priors lève une exception si la ligne du modèle est mal formatée."""
    new_header = _check_replace_modification(header_text_te2, old, new)
    assert new_header != header_text_te2
    with pytest.raises(ValueError, match=match):
        parse_group_priors(new_header)


def test_parse_group_priors_model_before_prior(header_text_te2):
    # on place "MODEL" avant les priors de groupe, ce qui est incorrect
    lines = header_text_te2.splitlines()
    i_group = lines.index("group G2 [S]")
    i_model = next(
        i for i in range(i_group, len(lines)) if lines[i].startswith("MODEL")
    )
    model_line = lines.pop(i_model)  # on retire la ligne MODEL de sa place
    lines.insert(i_group + 1, model_line)  # et on la met juste après "group G2 [S]"
    header_model_first = "\n".join(lines)
    with pytest.raises(
        ValueError,
        match="La section 'MODEL' doit être placée après les sections 'group'",
    ):
        parse_group_priors(header_model_first)


@pytest.mark.parametrize(
    "max_value,result",
    [
        pytest.param(1000, False, id="normal_case"),
        pytest.param(100, True, id="min=max"),
        pytest.param(100.0001, True, id="limite_case"),
        pytest.param(100.1, False, id="limite_case_inverse"),
        pytest.param(0, False, id="max_null"),
    ],
)
def test_is_constant_prior(max_value, result):
    """Vérifie la règle de filtrage des priors quasi-constants."""
    normal_prior = Prior(
        name="N1",
        category="N",
        law="UN",
        min=100,
        max=max_value,
        mean=0.0,
        sdshape=0.0,
    )
    assert is_constant_prior(normal_prior) is result


def test_get_parameter_used_by_model(header_text_te2):
    """Vérifie que la fonction get_parameter_used_by_model retourne bien le bon
    tuple de booléen pour le nom de modèle donné."""
    group_priors = parse_group_priors(header_text_te2)
    last_prior = group_priors["G3"][-1]
    assert get_parameter_used_by_model(last_prior) == (True, False)

    with pytest.raises(NotImplementedError, match="Le modèle mutationnel"):
        get_parameter_used_by_model(group_priors["G1"][0])

    prior_without_name_model = GroupPrior(
        group="G1",
        ms_or_seq=None,
        name=None,
        law=None,
        min=None,
        max=None,
        mean=None,
        sdshape=None,
        model=True,
        name_model=None,
        p_fixe=5,
        gams=6,
    )
    with pytest.raises(NotImplementedError, match="Le nom du modèle"):
        get_parameter_used_by_model(prior_without_name_model)
