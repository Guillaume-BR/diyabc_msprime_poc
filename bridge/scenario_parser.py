"""Parseur de header.txt vers les dataclasses de header_dataclasses.py.

Aucune valeur numérique n'est calculée ici (voir header_dataclasses.py
pour la justification) -- ce module ne fait que de la transcription
texte -> objets.

Vocabulaire géré : sample, merge, varNe, split (admixture) -- couvre les
6 scénarios du dataset human. Voir SplitEvent (header_dataclasses.py)
pour la sémantique exacte de split, vérifiée contre
history.cpp/particuleC.cpp.
"""

import re
import warnings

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

# Capture : "scenario 1 [0.16667] (16)" -> index=1, weight=0.16667, nlines=16
_SCENARIO_HEADER_RE = re.compile(r"^scenario\s+(\d+)\s+\[([\d.]+)\]\s+\((\d+)\)\s*$")


def split_scenario_blocks(header_text: str) -> list[str]:
    """Découpe header.txt en blocs bruts, un par scénario.

    Chaque bloc commence par sa ligne d'en-tête
    'scenario N [poids] (nlignes)' et s'arrête juste avant le bloc suivant
    (ou la fin de la section, ex: 'historical parameters priors').

    Args:
        header_text: Texte complet de header.txt.

    Returns:
        Un bloc brut par scénario, dans l'ordre du fichier.

    Raises:
        ValueError: Si aucun bloc 'scenario N [...] (...)' n'est trouvé.
    """
    lines = header_text.splitlines()

    # Repère les lignes d'index où démarre chaque scénario
    start_indices = [
        i for i, line in enumerate(lines) if _SCENARIO_HEADER_RE.match(line.strip())
    ]
    if not start_indices:
        raise ValueError(
            "Aucun bloc 'scenario N [...] (...)' trouvé dans le texte fourni"
        )

    # Borne de fin pour le tout dernier scénario : la section des priors,
    # si elle est présente, sinon la fin du fichier.
    priors_section_index = next(
        (
            i
            for i, line in enumerate(lines)
            if line.strip().startswith("historical parameters priors")
        ),
        len(lines),
    )

    blocks = []
    for k, start in enumerate(start_indices):
        end = (
            start_indices[k + 1] if k + 1 < len(start_indices) else priors_section_index
        )
        block = "\n".join(lines[start:end]).strip()
        blocks.append(block)
    return blocks


def _parse_event_line(line: str):
    """Transforme une ligne d'événement en objet Event correspondant.

    Ex: 't1 merge 2 1' -> MergeEvent(time_expr="t1", ancestral_pop=2,
    derived_pop=1). Vocabulaire de référence : src-JMC-C++/history.cpp
    (ScenarioC::read_events).

    Args:
        line: Une ligne d'événement du bloc scénario (ex: 't1 merge 2 1').

    `sample` n'accepte qu'un argument (`t sample pop`). DIYABC accepte aussi
    `t sample pop nM nF`, mais `nM`/`nF` (`nindMref`/`nindFref`) n'y sont
    jamais utilisés hors d'un affichage (`history.cpp:741-745`) : cette forme
    est refusée volontairement. `refsample`, qui n'en diffère que par ces deux
    valeurs obligatoires, n'est pas implémenté pour la même raison.

    Args:
        line: Une ligne d'événement du bloc scénario (ex: 't1 merge 2 1').

    Returns:
        Un SampleEvent, MergeEvent, VarNeEvent, VarNeLogEvent, SplitEvent,
        BottleneckEvent ou MigrationEvent selon le mot-clé rencontré.

    Raises:
        ValueError: Si la ligne a moins de deux tokens, si le nombre
            d'arguments ne correspond pas à l'action, ou si un numéro de
            population n'est pas un entier.
        NotImplementedError: Si le mot-clé d'action n'est pas dans
            sample/merge/varNe/varNeLog/split/mig/smig/bn/ibn.
    """
    tokens = line.split()
    if len(tokens) < 2:
        raise ValueError(f"Ligne d'événement mal formée : {line!r} (moins de 2 tokens)")
    time_expr, action = tokens[0], tokens[1].lower()
    args = tokens[2:]

    if action == "sample":
        # "t sample pop nM nF" refusé volontairement : voir la docstring.
        if len(args) != 1:
            raise ValueError(
                f"SampleEvent mal formé : {line!r}. Il faut un et un seul argument : 'population'."
            )
        if not args[0].isdigit():
            raise ValueError(
                f"SampleEvent mal formé : {line!r}. La population concernée doit être un entier."
            )
        return SampleEvent(time_expr=time_expr, pop=int(args[0]))

    if action == "merge":
        # ex: "t1 merge 2 1" -> ancestral_pop=2 (survit), derived_pop=1 (disparaît)
        if len(args) != 2:
            raise ValueError(
                f"MergeEvent mal formé : {line!r}. Il faut deux arguments : 'ancestral_pop derived_pop'."
            )
        if not args[0].isdigit() or not args[1].isdigit():
            raise ValueError(
                f"MergeEvent mal formé : {line!r}. Les populations concernées doivent être des entiers."
            )
        return MergeEvent(
            time_expr=time_expr,
            ancestral_pop=int(args[0]),
            derived_pop=int(args[1]),
        )

    if action == "varne":
        # ex: "t2-d3 varNe 3 Nbn3" -> pop=3, new_size_expr="Nbn3"
        if len(args) != 2:
            raise ValueError(
                f"VarNeEvent mal formé : {line!r}. Il faut deux arguments : 'population new_size_expr'."
            )
        if not args[0].isdigit():
            raise ValueError(
                f"VarNeEvent mal formé : {line!r}. La population concernée doit être un entier."
            )
        return VarNeEvent(
            time_expr=time_expr,
            pop=int(args[0]),
            new_size_expr=args[1],
        )

    if action == "bn" or action == "ibn":
        # ex : t1 ibn 4 200 ou t1 bn 4 0.8
        instantaneous = action == "ibn"
        arg = "strength" if instantaneous else "proportion"
        if len(args) != 2:
            raise ValueError(
                f"BottleneckEvent mal formé : {line!r}. Il faut deux arguments : 'population {arg}'."
            )

        if not args[0].isdigit():
            raise ValueError(
                f"BottleneckEvent mal formé : {line!r}. La population concernée doit être un entier."
            )

        strength = args[1] if instantaneous else None
        proportion = None if instantaneous else args[1]

        return BottleneckEvent(
            time_expr=time_expr,
            pop=int(args[0]),
            instantaneous=instantaneous,
            proportion=proportion,
            strength=strength,
        )

    if action == "varnelog":
        if len(args) != 3:
            raise ValueError(
                f"VarNeLogEvent mal formé : {line!r}. Il faut trois arguments : population founder_pop growth_rate"
            )
        if not args[0].isdigit():
            raise ValueError(
                f"VarNeLogEvent mal formé : {line!r}. La population concernée doit être un entier."
            )

        return VarNeLogEvent(
            time_expr=time_expr,
            pop=int(args[0]),
            founder_size_expr=args[1],
            growth_rate=args[2],
        )

    if action == "split":
        # ex: "t1 split 3 1 2 r1" -> derived_pop=3 (disparaît), ancestral_pops=[1, 2],
        # admixture_rates=["r1"] : la pop 1 reçoit chaque lignée de la pop 3 avec
        # probabilité r1, la pop 2 (dernière) le complément 1-r1. Forme à k
        # ancêtres : "t1 split 3 1 2 4 r1 r2" (k-1 taux) -- vérifié dans history.cpp::ScenarioC::
        # read_events (ordre des colonnes pop/pop1/pop2/admixrate) et
        # particuleC.cpp::ParticleC::split_pop (tirage réel : vers pop1 si
        # random() < admixrate, sinon vers pop2).
        if len(args) % 2 != 0:
            raise ValueError(
                f"SplitEvent mal formé : {line!r} (nombre de tokens incorrect)"
            )
        if len(args) < 4:
            raise ValueError(
                f"Au moins deux populations ancestrales sont attendues pour un événement split : {line!r}"
            )
        k = len(args) // 2

        if not all(arg.isdigit() for arg in args[: k + 1]):
            raise ValueError(
                f"SplitEvent mal formé : {line!r}. Les populations doivent être des entiers."
            )
        return SplitEvent(
            time_expr=time_expr,
            derived_pop=int(args[0]),
            ancestral_pops=[int(arg) for arg in args[1 : k + 1]],
            admixture_rates=args[k + 1 :],
        )

    if action == "mig" or action == "smig":
        if len(args) != 3:
            raise ValueError(
                f"MigrationEvent mal formé : {line!r}. Il faut trois arguments : 'pop_source pop_dest migration_rate'."
            )

        if not all(arg.isdigit() for arg in args[:2]):
            raise ValueError(
                f"MigrationEvent mal formé : {line!r}. Les populations concernées {args[:2]!r} doivent être des entiers."
            )
        source = int(args[0])
        dest = int(args[1])

        return MigrationEvent(
            time_expr=time_expr,
            symmetric=(action == "smig"),
            source=source,
            dest=dest,
            migration_rate=args[2],
        )

    raise NotImplementedError(
        f"Action '{action}' non gérée par ce parser (vocabulaire connu : "
        f"sample/varne/bn/ibn/varnelog/merge/split/mig/smig). Ligne : {line!r}"
    )


def parse_scenario_block(block_text: str) -> Scenario:
    """Transforme un bloc brut en objet Scenario rempli.

    Args:
        block_text: Bloc brut, en commençant par la ligne 'scenario N [...]'.

    Returns:
        Le Scenario correspondant.

    Raises:
        ValueError: Si la première ligne n'est pas un en-tête de scénario
            valide ('scenario N [poids] (nlignes)').
        NotImplementedError: Propagée par _parse_event_line si une ligne
            d'événement utilise un mot-clé non géré.
    """
    lines = [line.strip() for line in block_text.splitlines() if line.strip()]

    header_match = _SCENARIO_HEADER_RE.match(lines[0])
    if not header_match:
        raise ValueError(
            f"Première ligne inattendue, pas un en-tête de scénario : {lines[0]!r}"
        )
    index = int(header_match.group(1))
    weight = float(header_match.group(2))

    # Deuxième ligne : tailles de population initiales, ex: "N1 N2 N3 N4"
    initial_pop_size_exprs = lines[1].split()

    events = []
    for line in lines[2:]:
        events.append(_parse_event_line(line))

    return Scenario(
        index=index,
        weight=weight,
        initial_pop_size_exprs=initial_pop_size_exprs,
        events=events,
    )


def parse_header_scenarios(header_text: str) -> list[Scenario]:
    """Point d'entrée principal : header.txt complet -> liste de Scenario.

    NotImplementedError est avalée ici, volontairement
    (le bloc est ignoré avec un warning). On vérifie aussi que chaque scénario parsé
    respecte la logique voulue.

    Args:
        header_text: Texte complet de header.txt.

    Returns:
        Liste de Scenarios parsés avec succès. Un bloc dont le vocabulaire n'est
        pas géré est silencieusement ignoré (warning émis), pas levé.
    """
    blocks = split_scenario_blocks(header_text)
    scenarios = []
    for block in blocks:
        try:
            scenario = parse_scenario_block(block)
        except NotImplementedError as e:
            first_line = block.splitlines()[0]
            warnings.warn(f"Bloc '{first_line}' ignoré : {e}", stacklevel=2)
            continue
        check_scenario_logic(scenario)
        scenarios.append(scenario)
    return scenarios


def _check_varnelog_events(scenario: Scenario) -> None:
    """Vérifie les lignes VARNELOG d'un scénario (patch DIYABC v22, ScenarioC::checklogic).

    Comme DIYABC (fin de read_events), chaque VARNELOG est d'abord déplacé juste
    après le dernier `sample` : la position de la ligne dans le header, avant ou
    après sa fondation, est donc indifférente. Pour chaque VARNELOG, on cherche
    ensuite la fondation de sa population parmi les événements qui suivent.

    Args:
        scenario: Le scénario à vérifier.

    Raises:
        ValueError: Si un VARNE/VARNELOG de la même population précède sa
            fondation, si la population n'est fondée par aucun merge/split, ou
            si le temps de la ligne VARNELOG diffère (comparaison textuelle) de
            celui de l'événement fondateur.
    """
    list_events = [e for e in scenario.events if not isinstance(e, VarNeLogEvent)]
    list_varnelog_events = [e for e in scenario.events if isinstance(e, VarNeLogEvent)]
    idx_last_sample = max(
        (i for i, e in enumerate(list_events) if isinstance(e, SampleEvent)), default=-1
    )
    list_events_modified = (
        list_events[: idx_last_sample + 1]
        + list_varnelog_events
        + list_events[idx_last_sample + 1 :]
    )

    for i, e in enumerate(list_events_modified):
        if isinstance(e, VarNeLogEvent):
            time_event = e.time_expr
            pop_event = e.pop
            for j in range(i + 1, len(list_events_modified)):
                e2 = list_events_modified[j]

                if isinstance(e2, (VarNeLogEvent, VarNeEvent)) and e2.pop == pop_event:
                    raise ValueError(
                        f"Le scénario {scenario.index} est mal formé. Un VARNE/VARNELOG de la population {pop_event} précède sa fondation."
                    )
                if (
                    isinstance(e2, (MergeEvent, SplitEvent))
                    and e2.derived_pop == pop_event
                ):
                    if e2.time_expr != time_event:
                        raise ValueError(
                            f"Le scénario {scenario.index} est mal formé. La population {pop_event} est fondée à {time_event} mais fusionne ou se divise à {e2.time_expr}."
                        )
                    else:
                        break
            else:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. La population {pop_event} doit être fondée plus tard (merge x p ou split p x y ra)."
                )


_POP_FIELDS_BY_EVENT = {
    SampleEvent: ["pop"],
    MergeEvent: ["ancestral_pop", "derived_pop"],
    SplitEvent: ["derived_pop", "ancestral_pops"],
    BottleneckEvent: ["pop"],
    VarNeEvent: ["pop"],
    VarNeLogEvent: ["pop"],
    MigrationEvent: ["source", "dest"],
}


def _check_existing_populations(scenario: Scenario, n_pop: int) -> None:
    """Vérifie que chaque population citée par un événement est dans `[1, n_pop]`.

    Transcrit les gardes `1 <= pop <= nn0` de `ScenarioC::read_events`
    (`history.cpp`). Les champs lus pour chaque type d'événement sont ceux de
    `_POP_FIELDS_BY_EVENT`.

    Args:
        scenario: Le scénario à vérifier.
        n_pop: Le nombre de populations du scénario (nombre de tailles
            initiales sur sa deuxième ligne).

    Raises:
        ValueError: Si un événement cite une population hors de `[1, n_pop]`.
        TypeError: Si le type d'un événement est absent de
            `_POP_FIELDS_BY_EVENT` (table à compléter à l'ajout d'un événement).
    """
    for event in scenario.events:
        event_type = type(event)
        if event_type in _POP_FIELDS_BY_EVENT:
            for attr in _POP_FIELDS_BY_EVENT[event_type]:
                pop_value = getattr(event, attr)
                if isinstance(pop_value, list):
                    for pop in pop_value:
                        if not 1 <= pop <= n_pop:
                            raise ValueError(
                                f"Le scénario {scenario.index} est mal formé. La population {pop} de l'évènement {event!r} doit être comprise entre 1 et {n_pop}."
                            )
                else:
                    if not 1 <= pop_value <= n_pop:
                        raise ValueError(
                            f"Le scénario {scenario.index} est mal formé. La population {pop_value} de l'évènement {event!r} doit être comprise entre 1 et {n_pop}."
                        )
        else:
            raise TypeError(f"{event_type.__name__} absent de _POP_FIELDS_BY_EVENT")


def check_scenario_logic(scenario: Scenario) -> None:
    """Vérifie la cohérence logique d'un scénario (`ScenarioC::checklogic`).

    Dans l'ordre : populations dans `[1, n_pop]`, au moins un `sample`,
    lignes VARNELOG, puis, en parcourant les événements, chaque population
    visée existe au moment de l'événement, et une seule population reste à
    la fin. Les populations ancestrales d'un merge/split ne sont pas tenues
    d'exister (commenté dans le C++, voir CLAUDE.md).

    Args:
        scenario: Le scénario à vérifier.

    Raises:
        ValueError: Si le scénario n'est pas logique.
        TypeError: Propagée par `_check_existing_populations` si un type
            d'événement est absent de `_POP_FIELDS_BY_EVENT`.
    """
    # Vérification que les populations existent
    n_pop = len(scenario.initial_pop_size_exprs)
    _check_existing_populations(scenario, n_pop)

    # Vérification que les populations sont échantillonnées
    if not any(isinstance(e, SampleEvent) for e in scenario.events):
        raise ValueError(
            f"Le scénario {scenario.index} est mal formé. Aucune population n'est échantillonnée."
        )

    _check_varnelog_events(scenario)
    existing_pop = set()
    for event in scenario.events:
        if isinstance(event, SampleEvent):
            existing_pop.add(event.pop)

        if isinstance(event, MergeEvent):
            if event.derived_pop not in existing_pop:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. La population dérivée {event.derived_pop} de l'évènement {event!r} n'est pas échantillonnée."
                )
            if event.ancestral_pop == event.derived_pop:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. Les populations ancestrale et dérivée de l'évènement {event!r} doivent être différentes."
                )
            existing_pop.add(event.ancestral_pop)
            existing_pop.remove(event.derived_pop)

        if isinstance(event, VarNeEvent) and event.pop not in existing_pop:
            raise ValueError(
                f"Le scénario {scenario.index} est mal formé. La population {event.pop} de l'évènement {event!r} n'est pas échantillonnée."
            )

        if isinstance(event, BottleneckEvent) and event.pop not in existing_pop:
            raise ValueError(
                f"Le scénario {scenario.index} est mal formé. La population {event.pop} de l'évènement {event!r} n'est pas échantillonnée."
            )

        if isinstance(event, VarNeLogEvent):
            continue  # VarNeLogEvent est géré par _check_varnelog_events

        if isinstance(event, SplitEvent):
            if event.derived_pop not in existing_pop:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. La population dérivée {event.derived_pop} de l'évènement {event!r} n'est pas échantillonnée."
                )
            existing_pop.remove(event.derived_pop)
            if len(event.ancestral_pops) != len(set(event.ancestral_pops)):
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. Les populations ancestrales {event.ancestral_pops!r} doivent être disctinctes."
                )
            else:
                for pop in event.ancestral_pops:
                    existing_pop.add(pop)

        if isinstance(event, MigrationEvent):
            if event.source not in existing_pop or event.dest not in existing_pop:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. Les populations source et dérivée de l'évènement {event!r} ne sont pas échantillonnées."
                )
            if event.source == event.dest:
                raise ValueError(
                    f"Le scénario {scenario.index} est mal formé. Populations source et dérivée de l'évènement {event!r} doivent être différentes."
                )

    nb_ancestral_pop = len(existing_pop)
    if nb_ancestral_pop != 1:
        raise ValueError(
            f"Le scénario {scenario.index} est mal formé. Nombre de populations ancestrales : {nb_ancestral_pop!r} au lieu de 1."
        )


def is_serial_scenario(scenario: Scenario) -> bool:
    """Indique si un scénario échantillonne deux fois la même population.

    C'est la définition exacte de l'échantillonnage sériel/temporel : un
    scénario peut déclarer plusieurs lignes `sample` visant la même
    population à des dates différentes (reference/human_seriel : quatre
    `sample 1` aux temps 0, 50, 200, 500). Le critère porte sur les
    événements `sample` seuls, jamais sur `npop` -- un scénario peut
    déclarer des populations jamais échantillonnées (ancestrales ou
    non observées, cf. toy_example2_ms_dna et ses 5 populations pour 2
    échantillons), ce qui rendrait une comparaison à `npop` trompeuse.

    Args:
        scenario: Le scénario à tester.

    Returns:
        True si au moins une population porte plus d'un événement
        `sample`.
    """
    sampled_pops = [
        event.pop for event in scenario.events if isinstance(event, SampleEvent)
    ]
    return len(sampled_pops) > len(set(sampled_pops))
