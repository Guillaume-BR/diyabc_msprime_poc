"""Vérifie observed_data : comptage d'individus par population, mapping indice-
de-scénario -> nom réel de population, sex-ratio et sexe par individu (ces deux
derniers nécessaires pour les futurs loci <X>/<Y>/<M>, voir
notes/exploration.md)."""

import pytest
from conftest import (
    OBSERVED_MSS_FILE_TE2,
    OBSERVED_MSS_FILE_TE2_XY,
    OBSERVED_SNP_FILE_HUMAN,
    OBSERVED_SNP_FILE_TE3,
    OBSERVED_SNP_FILE_TE4,
    OBSERVED_SNP_FILE_TE4_MRCI,
    OBSERVED_SNP_FILE_TE5,
)

from bridge.header_dataclasses import LociDescriptionDetailed
from bridge.loci_parser import parse_loci_description
from bridge.observed_data import (
    _zero_low_reads_for_one_sample,
    allele_bounds_per_locus,
    base_frequency_by_locus,
    coalescence_coefficient,
    count_individuals_per_sample,
    detect_snp_file_type,
    individual_sexes_from_locus_genotype,
    individual_sexes_per_sample,
    observed_count_sample,
    observed_microsatellites,
    observed_reads,
    observed_sequences,
    parse_maf_ratio,
    parse_mrc_ratio,
    parse_mrci_ratio,
    parse_sex_ratio,
    sample_index_to_name,
)


@pytest.mark.parametrize(
    "file,ind_pool", [(OBSERVED_SNP_FILE_HUMAN, "IND"), (OBSERVED_SNP_FILE_TE4, "POOL")]
)
def test_detect_snp_file_type(file, ind_pool):
    """Vérifie que le type de fichier .snp : INDSEQ (individus par ligne) ou
    POOLSEQ (pools par ligne) est correctement détecté pour les fichiers de
    référence human et toy_example4."""
    assert detect_snp_file_type(file) == ind_pool


def test_count_individuals_per_sample():
    """Vérifie que le comptage retrouve bien les 4 populations à 30 individus
    chacune, annoncées en commentaire dans le fichier."""
    counts_human = count_individuals_per_sample(OBSERVED_SNP_FILE_HUMAN)
    counts_te4 = count_individuals_per_sample(OBSERVED_SNP_FILE_TE4)

    assert set(counts_human.keys()) == {"ASW", "YRI", "CHB", "GBR"}
    assert all(n == 30 for n in counts_human.values())
    assert counts_te4 == {"POP1": 200, "POP2": 200, "POP3": 200, "POP4": 200}


def test_sample_index_to_name():
    """Vérifie le mapping indice de scénario (1-indexed) -> nom réel de
    population, dans l'ordre d'apparition du fichier .snp."""
    mapping = sample_index_to_name(OBSERVED_SNP_FILE_HUMAN)

    assert mapping == {1: "ASW", 2: "YRI", 3: "CHB", 4: "GBR"}


@pytest.mark.parametrize(
    "file,sex_ratio",
    [
        (OBSERVED_SNP_FILE_HUMAN, 0.5),
        (OBSERVED_SNP_FILE_TE5, 0.428571 / (1 + 0.428571)),
    ],
)
def test_parse_sex_ratio(file, sex_ratio):
    """Vérifie que le parsing du fichier snp renvoie bien la bonne
    proportion."""
    assert parse_sex_ratio(file) == sex_ratio


@pytest.mark.parametrize(
    "file,maf_ratio",
    [
        (OBSERVED_SNP_FILE_HUMAN, 0.0),
        (OBSERVED_SNP_FILE_TE5, 0.0),
        (OBSERVED_SNP_FILE_TE3, 0.05),
    ],
)
def test_parse_maf_ratio(file, maf_ratio):
    """Vérifie que le parsing du fichier snp renvoie bien la bonne
    proportion."""
    assert parse_maf_ratio(file) == maf_ratio


@pytest.mark.parametrize(
    "file,mrc_ratio",
    [
        (OBSERVED_SNP_FILE_HUMAN, 1),
        (OBSERVED_SNP_FILE_TE5, 1),
        (OBSERVED_SNP_FILE_TE3, 1),
        (OBSERVED_SNP_FILE_TE4, 5),
    ],
)
def test_parse_mrc_ratio(file, mrc_ratio):
    """Vérifie que le parsing du fichier snp renvoie bien la bonne
    proportion."""
    assert parse_mrc_ratio(file) == mrc_ratio


@pytest.mark.parametrize(
    "file,mrci_ratio",
    [
        pytest.param(OBSERVED_SNP_FILE_HUMAN, 0, id="human"),
        pytest.param(OBSERVED_SNP_FILE_TE5, 0, id="te5"),
        pytest.param(OBSERVED_SNP_FILE_TE3, 0, id="te3"),
        pytest.param(OBSERVED_SNP_FILE_TE4, 0, id="te4"),
        pytest.param(OBSERVED_SNP_FILE_TE4_MRCI, 1, id="te4_mrci"),
    ],
)
def test_parse_mrci_ratio(file, mrci_ratio):
    """Vérifie que le parsing du fichier snp renvoie bien la bonne
    proportion."""
    assert parse_mrci_ratio(file) == mrci_ratio


def test_observed_reads(header_text_te4):
    """Vérifie que le parsing du fichier snp renvoie bien le nombre de reads
    observés par population, pour les fichiers POOLSEQ toy_example4 et
    toy_example5, APRÈS purge des loci sous le seuil MRC (<MRC=5> ici) --
    reproduit DataC::purgelocMRCPOOLSEQ, qui élimine ces loci au
    chargement, avant toute utilisation. Le tout premier locus BRUT du
    fichier ({"POP1": (0, 93), "POP2": (0, 100), "POP3": (1, 116),
    "POP4": (0, 139)}) a min(somme reads1, somme reads2) = min(1, 447) =
    1 < 5 -- il doit donc être absent du résultat ; le premier élément
    retourné est le premier locus du fichier qui passe réellement le
    seuil."""
    max_loci = parse_loci_description(header_text_te4).loci_counts_by_heritage["A"]
    observed_reads_te4 = observed_reads(OBSERVED_SNP_FILE_TE4, num_loci=max_loci)
    observed_reads_te4_total = observed_reads(OBSERVED_SNP_FILE_TE4, num_loci=None)
    assert len(observed_reads_te4) == 100
    assert (
        len(observed_reads_te4_total) == 14388
    )  # 10x plus de loci bruts dans le fichier
    assert observed_reads_te4[0] == {
        "POP1": (52, 112),
        "POP2": (29, 95),
        "POP3": (45, 106),
        "POP4": (18, 93),
    }
    with pytest.raises(ValueError, match="format POOLSEQ"):
        observed_reads(OBSERVED_SNP_FILE_HUMAN)  # fichier INDSEQ


@pytest.mark.parametrize(
    "reads,expected",
    [
        ((1, 100), (0, 99)),
        ((99, 100), (99, 99)),
        ((2, 100), (2, 100)),
        ((0, 1), (0, 0)),
        ((1, 2), (0, 0)),
    ],
)
def test_zero_low_reads_for_one_sample(reads, expected):
    assert _zero_low_reads_for_one_sample(reads, 1) == expected


def test_individual_sexes_per_sample():
    """Sur human (dataset <A>-only), le sexe n'est jamais renseigné : les 120
    individus doivent tous ressortir en "9" (sexe inconnu, cf.

    data.cpp:702-704). Sur toy_example5 (qui a des loci <X>/<Y>/<M>), le
    sexe est réellement renseigné : on doit retrouver 10 M et 10 F par
    échantillon, cohérent avec les 20 individus par échantillon comptés
    par test_count_individuals_per_sample.
    """
    sexes_human = individual_sexes_per_sample(OBSERVED_SNP_FILE_HUMAN)

    assert set(sexes_human.keys()) == {"ASW", "YRI", "CHB", "GBR"}
    assert all(sexes == ["9"] * 30 for sexes in sexes_human.values())

    sexes_te5 = individual_sexes_per_sample(OBSERVED_SNP_FILE_TE5)

    assert set(sexes_te5.keys()) == {"P1", "P2", "P3"}
    for sexes in sexes_te5.values():
        assert len(sexes) == 20
        assert sexes.count("M") == 10
        assert sexes.count("F") == 10


def test_coalescence_coefficient():
    """Vérifie que le coefficient de coalescence est bien calculé pour human
    (dataset <A>-only) et toy_example5 (qui a des loci <X>/<Y>/<M>)."""
    sexe_ratio_human = parse_sex_ratio(OBSERVED_SNP_FILE_HUMAN)
    assert coalescence_coefficient("A", sexe_ratio_human) == 16 * sexe_ratio_human * (
        1 - sexe_ratio_human
    )

    sexe_ratio_te5 = parse_sex_ratio(OBSERVED_SNP_FILE_TE5)
    assert coalescence_coefficient("X", sexe_ratio_te5) == 18 * sexe_ratio_te5 * (
        1 - sexe_ratio_te5
    ) / (1 + sexe_ratio_te5)

    with pytest.raises(
        NotImplementedError,
        match="Type de locus inconnu pour le calcul du coefficient de coalescence : 'Z'",
    ):
        coalescence_coefficient("Z", sexe_ratio_te5)  # type de locus inconnu


# -----------------------------------------------------------
# Tests pour les séquences ADN
# -----------------------------------------------------------


def test_observed_sequences(header_text_te2):
    """Vérifie que le parsing du fichier snp renvoie bien les séquences
    observées par individu, pour le fichier toy_example2 (dataset <A>+<M> avec
    3 populations)."""
    list_loci = parse_loci_description(header_text_te2)
    nb_seq = len([locus for locus in list_loci if locus.ms_or_seq == "S"])
    sequences_te2 = observed_sequences(OBSERVED_MSS_FILE_TE2, list_loci)
    assert len(sequences_te2.keys()) == nb_seq
    assert len(sequences_te2[list(sequences_te2.keys())[0]]) == 80
    assert (
        sequences_te2[list(sequences_te2.keys())[0]][0]
        == "GGGGAGGATTTGGCCCTTGCAAAAACAAGGGCTCAACTACGTCCCGCGATCTTGCTTACTTCCACAATCGGTAGCTCATCTTTAAGCACAGCAGAGAAAA"
    )


def test_observed_count_sample():
    """Vérifie que le comptage du nombre d'individus par population est correct
    pour le fichier toy_example2 (dataset <A>+<M> avec 3 populations)."""
    population_counts = observed_count_sample(OBSERVED_MSS_FILE_TE2)
    assert population_counts == {"pop1": 20, "pop2": 20}


def test_base_frequency_by_locus(header_text_te2):
    """Vérifie que le calcul des fréquences de bases par locus est correct pour
    le fichier toy_example2 (dataset <A>+<M> avec 3 populations)."""
    list_loci = parse_loci_description(header_text_te2)
    sequences_te2 = observed_sequences(OBSERVED_MSS_FILE_TE2, list_loci)
    base_freqs = base_frequency_by_locus(sequences_te2)
    assert len(base_freqs.keys()) == len(sequences_te2.keys())
    for _, freqs in base_freqs.items():
        total_freq = sum(freqs.values())
        assert (
            abs(total_freq - 1.0) < 1e-6
        )  # La somme des fréquences doit être proche de 1
    assert base_freqs[list(base_freqs.keys())[0]]["pi_A"] == 0.29


def test_base_frequency_by_locus_limites():
    """Vérifie le comportement de base_frequency_by_locus dans les cas
    limites."""
    # test du cas limite avec que des N ou des - dans les séquences
    sequence_test = {
        "locus_test": ["NNNNNNNNNN", "----------", "NNNNNNNNNN", "----------"]
    }
    base_freqs_test = base_frequency_by_locus(sequence_test)
    assert base_freqs_test["locus_test"]["pi_A"] == 0.0
    assert base_freqs_test["locus_test"]["pi_C"] == 0.0
    assert base_freqs_test["locus_test"]["pi_G"] == 0.0
    assert base_freqs_test["locus_test"]["pi_T"] == 0.0


def test_base_frequency_by_locus_invalid_base():
    """Vérifie le comportement de base_frequency_by_locus avec des bases
    invalides."""
    # test du cas avec une séquence qui contient un caractère inconnu
    sequence_test_invalid = {
        "locus_test_invalid": ["ACGTACGTAC", "ACGTACGTAC", "ACGTACGTAC", "ACGTACGTAX"]
    }
    with pytest.raises(ValueError, match="Base inattendue"):
        base_frequency_by_locus(sequence_test_invalid)


def test_observed_microsatellites(header_text_te2_XY):
    """Vérifie que le parsing du fichier mss renvoie bien les microsatellites
    observés par individu, pour le fichier toy_example2_xy (dataset <A>+<X>+<Y>
    avec 2 populations)."""
    list_loci = parse_loci_description(header_text_te2_XY)
    microsatellites_te2 = observed_microsatellites(OBSERVED_MSS_FILE_TE2_XY, list_loci)
    for _, alleles_list in microsatellites_te2.items():
        assert len(alleles_list) == 40  # 80 individus au total
        for alleles in alleles_list:
            assert len(alleles) <= 2  # Chaque individu a 0, 1 ou 2 allèles
            assert all(
                isinstance(allele, int) for allele in alleles
            )  # Les allèles sont des entiers
    assert microsatellites_te2[list(microsatellites_te2.keys())[0]][0] == [191]
    assert microsatellites_te2[list(microsatellites_te2.keys())[8]][0] == []
    assert microsatellites_te2[list(microsatellites_te2.keys())[8]][1] == [187, 229]
    assert microsatellites_te2[list(microsatellites_te2.keys())[9]][20] == []


def test_individual_sexes_from_locus_genotype(header_text_te2, header_text_te2_XY):
    """Vérifie que le parsing du fichier mss renvoie bien les sexes des
    individus par population pour le fichier toy_example2_xy (dataset
    <A>+<X>+<Y> avec 2 populations)."""
    list_loci = parse_loci_description(header_text_te2)
    locus_name = "Locus_S_A_11_"
    sexes = individual_sexes_from_locus_genotype(
        mss_file_path=OBSERVED_MSS_FILE_TE2, list_loci=list_loci, locus_name=locus_name
    )
    assert len(sexes) == 2  # 2 populations
    assert sexes["pop1"] == ["F"] * 20

    list_loci_XY = parse_loci_description(header_text_te2_XY)

    locus_name_X_seq = "Locus_S_A_11_"
    sexes = individual_sexes_from_locus_genotype(
        mss_file_path=OBSERVED_MSS_FILE_TE2_XY,
        list_loci=list_loci_XY,
        locus_name=locus_name_X_seq,
    )
    assert sexes["pop1"][0] == "M"
    assert sexes["pop1"][10] == "F"

    locus_name_Y_ms = "Locus_M_A_10_"
    sexes = individual_sexes_from_locus_genotype(
        mss_file_path=OBSERVED_MSS_FILE_TE2_XY,
        list_loci=list_loci_XY,
        locus_name=locus_name_Y_ms,
    )
    assert sexes["pop1"] == ["M"] * 20
    assert sexes["pop2"] == ["F"] * 20

    locus_name_X_seq = "Locus_S_A_11_"
    sexes = individual_sexes_from_locus_genotype(
        mss_file_path=OBSERVED_MSS_FILE_TE2_XY,
        list_loci=list_loci_XY,
        locus_name=locus_name_X_seq,
    )
    assert sexes["pop1"][0] == "M"
    assert sexes["pop1"][10] == "F"

    locus_name_Y_seq = "Locus_S_M_20_"
    sexes = individual_sexes_from_locus_genotype(
        mss_file_path=OBSERVED_MSS_FILE_TE2_XY,
        list_loci=list_loci_XY,
        locus_name=locus_name_Y_seq,
    )
    assert sexes["pop1"][0] == "M"
    assert sexes["pop1"][10] == "F"


def test_allele_bounds_per_locus(header_text_te2_XY):
    """Vérifie que le parsing du fichier mss renvoie bien les bornes d'allèles
    par locus pour le fichier toy_example2_xy (dataset <A>+<X>+<Y> avec 2
    populations)."""
    list_loci = parse_loci_description(header_text_te2_XY)
    microsatellites_te2 = observed_microsatellites(OBSERVED_MSS_FILE_TE2_XY, list_loci)

    allele_bounds = allele_bounds_per_locus(microsatellites_te2, list_loci)
    list_loci_M = [locus for locus in list_loci if locus.ms_or_seq == "M"]
    assert len(allele_bounds) == len(list_loci_M)
    bounds_MA1 = allele_bounds["Locus_M_A_1_"]
    assert bounds_MA1[0] == 162
    assert bounds_MA1[1] == 240

    with pytest.raises(ValueError, match="Aucun allèle observé"):
        allele_bounds_per_locus({"Locus_M_A_1_": [[]]}, list_loci)

    with pytest.raises(ValueError, match="non trouvé dans la liste"):
        allele_bounds_per_locus(
            microsatellites_te2,
            [
                LociDescriptionDetailed(
                    name="Locus_M_A_999_",
                    heritage="A",
                    ms_or_seq="M",
                    group="A",
                    motif_size=3,
                    motif_range=10,
                    dnalength=None,
                )
            ],
        )

    with pytest.raises(ValueError, match="motif_range"):
        locus_etroit = LociDescriptionDetailed(
            name="Locus_M_A_1_",
            heritage="A",
            ms_or_seq="M",
            group="A",
            motif_size=2,
            motif_range=2,
            dnalength=None,
        )
        allele_bounds_per_locus({"Locus_M_A_1_": [[100], [200]]}, [locus_etroit])
