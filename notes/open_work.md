
B. Validations par une réplique indépendante (un nouveau reftable DIYABC, pas du code)

4. 4 populations non sérielles avec admixture (toy_example2_ms_dna_50loci_K2P_4pop) : un seul reftable DIYABC. Le test des signes est significatif au scénario 2 (â0,27 %), probablement le résidu du nombre de loci, mais indécidable sans second reftable. : **Nouveau Rejeu fait :** pas de souci côté KS et côté signe : signes 96/222   p = 5.14e-02   rdiff médian +0.122 %

5. AML_2_3.1.2 sur toy_example1_ms_seriel : signe stable (+2,3 à +3,8 %, p 0,028-0,162) sur un reftable, absent sur l'autre. Il faut un troisième reftable.
**Nouveau Reftable :** Fait pas de AML_2_3.1.2

6. MicroSat G1 du jeu sériel MicroSat + DNA (LIK/MGW/N2P du scénario 2, 10 loci) : reviennent d'un reftable à l'autre, Â« probablement le résidu du nombre de loci, non décidé Â».
**Sur le scénario2, on rertouve les stats citées.**

7. toy_example5_with_maf : une seule réplique par cellule, sauf <M>. MÃªme remarque pour human_seriel et toy_example3_500loci.
**Fait**
scenario1 : tout ok
scenario2 : tout ok aussi

C. Vérifications partielles à compléter

8. PoolSeq avec un sex-ratio != 0,5 : «valeurs identiques» rapportées, mais le sex-ratio, le nombre de particules et le nombre de flags n'ont pas été notés. A refaire en les consignant.
**Fait**
sex ratio : 0.23076923076923075
Scenario 1 : signes 65/127   p = 8.59e-01   rdiff médian -0.076 %, et KS ok
Scenario 2 : signes 44/127   p = 6.85e-04   rdiff médian +0.636 % et ks 3/140 FST1m, FST1v et Hbm

Rejeu 2
Scenario1 : signes 35/127   p = 4.36e-07   rdiff médian +0.986 % et ks ok
scenario2 : signes 46/127   p = 2.42e-03   rdiff médian +0.965 % et ks 1/140 F3v

9. Test des signes sur la série d'optimisation MicroSat : jamais lancé (le KS seul a été vérifié).
**Fait**
Scenario1 : Signes signes 106/150   p = 4.40e-07   rdiff médian -0.713 % et KS 0/161
Scenario2 : signes 114/150   p = 1.22e-10   rdiff médian -0.723 % et KS 0/161


10. 3 colonnes non gardées dans la validation de toy_example3_500loci (127 colonnes chez vous, 130 chez moi), lesquelles n'est pas consigné.
Pas d'explication, c'est la même chose pour chaque reference, il y a tjs moins de stats validé que de stats déclarées dans le header. 
**corrigé**

11. Aucun script d'identité pour les chemins de rejeu : compare_particles_* ne couvre que le tirage. Un rejeu cassé passerait (déjà arrivé pour le sériel IndSeq).
**Je ne comprends pas** 


D. Fonctionnalités non faites : pas important pour le moment vu que diyabc ne le fait pas

12. Ãchantillonnage sériel avec <X>/<Y> : refusé par raise_if_serial_with_sex_linked_loci. Aucun dataset ne permettrait de le valider.
13. DNA <X>/<Y> : implémenté mais validé seulement sur un jeu synthétique, car le vrai binaire DIYABC plante dessus.
14. Performance (aucune urgence, pistes closes ou Â« pause Â») : MicroSat (4,6x), DNA (â 6,3x), IndSeq MAF > 0 (3,7x). Le CLAUDE.md dit que les gains restants demandent du batching, avec risque sur l'ordre des sommes.


15. Restent ouverts, déjà dans results.md :
- l'effet pour MicroSat, DNA et mixte, qui est aussi ouvert pour les migrations ;
- l'échelle de temps de strength pour les loci en ploidy = 1 (<X>, <Y>, <M>, <H>), que je n'ai pas étudiée.

16. Les `replay_reftable_simulation_*` (snp, dna, microsat, mixed) reçoivent `priors` en argument, alors qu'elles lisent déjà `header_text` : rien ne garantit que ces priors viennent du même header. Piste : les parser dans la fonction et retirer l'argument. C'est un changement de signature qui touche les 4 scripts `replay_diyabc_priors_*.py` (et les notebooks éventuels) ; aucun test n'appelle ces fonctions, donc une casse ne se verrait qu'au prochain rejeu. Les scripts garderont leur propre `parse_priors`, car `write_reftable_txt` en a besoin. À faire APRÈS le contrôle de l'ordre des dates de migration, dans un commit séparé (16/12/2026).
**Fait le 17/12/2026**

17. Ordre des dates de migration (16/12) : les littéraux inversés (`1200 mig 1 2 m` puis `200 mig 1 2 0`) sont refusés comme les paramètres, alors que le modèle est bien défini (la ligne `0` est sans effet). À revoir à l'usage. Non traité : signaler une ligne `MIG ... 0` inutile (arrêt d'une migration jamais commencée).

18. Prior constant dans le trailer (21/12) : DIYABC garde un prior constant (ex. `e T UN[1,1]`) dans le trailer et la 1re ligne du reftable texte, avec une case VIDE sur chaque ligne. `rewrite_real_reftable_txt` le refuse (« Colonnes historiques ... incohérentes », différence `['e']`) car `_kept_param_names_by_scenario` exclut les constants. À corriger (écrire `nan`), probablement aussi `parse_real_reftable_params`, avec un test ; contourné sur `human_multi_adm` par `e T UN[1,2]`.
**Fait**
