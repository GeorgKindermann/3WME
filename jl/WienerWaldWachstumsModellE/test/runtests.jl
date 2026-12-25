using Test
using WienerWaldWachstumsModellE

@testset "WienerWaldWachstumsModellE.jl" begin

    # ==========================================================================
    # 1. YIELD TABLE MODEL
    # ==========================================================================
    @testset "YieldTableModel" begin
        sp = get_species(:PiAb)
        @test sp.code == :PiAb
        @test get_species("PiAb").code == :PiAb

        # Bonität & Rückrechnung (Round-Trip)
        si = SiteSpec(sp, 32.0)
        @test heightAtAge(si, 100.0) ≈ 32.0 atol=1e-6
        @test siteIndex(sp, 100.0, 32.0) ≈ 32.0 atol=1e-6

        h50 = heightAtAge(si, 50.0)
        @test siteIndex(sp, 50.0, h50) ≈ 32.0 atol=1e-4
        @test ageAtHeight(si, h50) ≈ 50.0 atol=1e-4

        # Monotonie & Plausibilität
        @test heightAtAge(si, 20.0) < heightAtAge(si, 60.0) < heightAtAge(si, 100.0)
        @test calc_h_avg(si, h50) <= h50
        @test gwlAtHeight(si, h50) >= volAtHeight(si, h50)
        @test calc_dr(si, 50.0) ≈ calc_dbh(si, 50.0) + 1.3 atol=1e-6
        @test uDgzMax(si) > 0.0
    end

    # ==========================================================================
    # 2. STEM TAPER & FORM FACTOR MODEL
    # ==========================================================================
    @testset "StemTaperModel" begin
        # Prüft, ob alle Arten im TOML (inkl. bark-Referenzen) sauber laden
        params = initTaperParams!()
        @test haskey(params, :PiAb)
        @test haskey(params, :AbAl)

        tsp = get_taper_species(:PiAb)
        @test dbh_to_dr(tsp, 30.0, 20.0) ≈ 31.3
        @test dr_to_dbh(31.3, 20.0) ≈ 30.0
        @test dr_to_dbh(1.0, 0.8) == 0.0

        tp = TaperProfile(tsp, 20.0, 31.3)

        # C1-Stetigkeit am Inflexionspunkt hw & Verankerung bei BHD (1.3 m)
        @test diameter_at_height(tp, 1.3; bark=true) ≈ 30.0 atol=1e-4
        @test diameter_at_height(tp, tp.hw) ≈ tp.dw atol=1e-6
        @test diameter_at_height(tp, 0.0) > diameter_at_height(tp, 5.0) > diameter_at_height(tp, 15.0)

        # Rindenabzug & Höhen-Inversion (m.R. und o.R.)
        d5_ob = diameter_at_height(tp, 5.0; bark=true)
        d5_ub = diameter_at_height(tp, 5.0; bark=false)
        @test d5_ub < d5_ob
        @test height_at_diameter(tp, d5_ob; bark=true)  ≈ 5.0 atol=1e-4
        @test height_at_diameter(tp, d5_ub; bark=false) ≈ 5.0 atol=1e-4

        # Volumen & Formzahl
        v_ob = single_tree_volume(tp; bark=true)
        v_ub = single_tree_volume(tp; bark=false)
        @test v_ob > v_ub > 0.0
        @test segment_volume(tp, 0.0, tp.hw) + segment_volume(tp, tp.hw, tp.H) ≈ v_ob atol=1e-8

        f_ob = form_factor(tp; bark=true)
        f_ub = form_factor(tp; bark=false)
        @test 0.25 < f_ub < f_ob < 0.70

        # Stammzahl-Konsistenz: N * v_tree == V
        N = stem_density(450.0, tp; bark=true)
        @test N * v_ob ≈ 450.0 atol=1e-6

        # Unsicherheitsbereich
        v_lo, v_hi = volume_range(tsp, v_ob; k=1.96)
        @test v_lo < v_ob < v_hi

        # Jungbaum-Grenzfall H < 1.3 m
        tp_young = TaperProfile(tsp, 0.9, dbh_to_dr(tsp, 0.0, 0.9))
        @test single_tree_volume(tp_young) > 0.0
        @test 0.2 < form_factor(tp_young) < 1.0

        # Jungwuchsstetigkeit (ohne Zugriff auf interne Felder)
        @test tsp.dt_max ≈ 0.80
        @test get_taper_species(:FaSy).dt_max ≈ 0.35

        tp_1299 = TaperProfile(tsp, 1.299)
        dbh_1301 = diameter_at_height(tp_1299, 1.298) # natürlicher Durchmesser 1 mm unter Wipfel
        tp_1301 = TaperProfile(tsp, 1.301, dbh_to_dr(tsp, dbh_1301, 1.301))

        # Volumenstetigkeit beim Wechsel von H < 1.3 m zu H > 1.3 m
        @test single_tree_volume(tp_1299) ≈ single_tree_volume(tp_1301) atol=1e-5

        # Exakter minimaler BHD > 0 bei H = 1.301 m (kein künstliches Hochziehen auf dt_max)
        tp_tiny_dbh = TaperProfile(tsp, 1.301, dbh_to_dr(tsp, 0.001, 1.301))
        @test diameter_at_height(tp_tiny_dbh, 1.3) ≈ 0.001 atol=1e-6
        @test single_tree_volume(tp_tiny_dbh) > 0.0

        # Exakter BHD = 0 bei H = 1.3 m (mit dt = 0.0)
        tp_exact_13 = TaperProfile(tsp, 1.3, nothing; dt = 0.0)
        @test diameter_at_height(tp_exact_13, 1.3) ≈ 0.0 atol=1e-6
        @test single_tree_volume(tp_exact_13) > 0.0

        # Optionale Parameter: dr = nothing, Wurzelhalsdurchmesser d0 & Wipfeldurchmesser dt
        tp_young_nothing = TaperProfile(tsp, 0.9)
        @test tp_young_nothing.dr ≈ dbh_to_dr(tsp, 0.0, 0.9) atol=1e-6
        @test single_tree_volume(tp_young_nothing) > 0.0

        tp_young_d0 = TaperProfile(tsp, 0.9; d0 = 2.5, dt = 0.4)
        @test diameter_at_height(tp_young_d0, 0.0) ≈ 2.5 atol=1e-6
        @test diameter_at_height(tp_young_d0, 0.9) ≈ 0.4 atol=1e-6

        tp_adult_custom = TaperProfile(tsp, 20.0, 31.3; d0 = 38.0, dt = 1.5)
        @test diameter_at_height(tp_adult_custom, 0.0) ≈ 38.0 atol=1e-4
        @test diameter_at_height(tp_adult_custom, 1.3) ≈ 30.0 atol=1e-4
        @test diameter_at_height(tp_adult_custom, 20.0) ≈ 1.5 atol=1e-6

        # Fehlerbehandlung bei unzulässigen Kombinationen
        @test_throws ErrorException TaperProfile(tsp, 5.0)
        @test_throws ErrorException TaperProfile(tsp, 20.0, 31.3; d0 = 25.0) # d0 < BHD
    end

    # ==========================================================================
    # 3. BIOMASS & CARBON MODEL
    # ==========================================================================
    @testset "BiomassModel" begin
        # Prüft, ob alle 47 Arten & `inherits`-Ketten sauber aufgelöst werden
        b_params = initBiomassParams!()
        @test length(b_params) >= 40
        @test b_params[:AbAl].wood_density == 361.0
        @test b_params[:AceX].wood_density == 521.0

        bsp_piab = get_biomass_species(:PiAb)
        bsp_fasy = get_biomass_species(:FaSy)
        tp = TaperProfile(:PiAb, 20.0, 31.3)

        bm_def = tree_biomass(bsp_piab, tp; age=60)
        @test bm_def.stem > 0.0
        @test bm_def.bark > 0.0
        @test bm_def.leaf > 0.0
        @test bm_def.branch > 0.0
        @test bm_def.branch_dry > 0.0
        @test bm_def.root > 0.0
        @test total_biomass(bm_def) > aboveground_biomass(bm_def)

        # Alternative Teilmodelle prüfen (Eckmüllner 2006 & Expansions-Wurzeln)
        bm_alt = tree_biomass(bsp_piab, tp; age=60,
                              leaf_model=:eckmuellner2006,
                              branch_model=:eckmuellner2006,
                              root_model=:expansion)
        @test bm_alt.leaf != bm_def.leaf
        @test bm_alt.root ≈ 0.20 * bm_alt.stem + 0.30 * bm_alt.leaf atol=1e-6

        # Buche (Totäste = 0, alternative Astmodelle)
        tp_fasy = TaperProfile(:FaSy, 22.0, 29.3)
        bm_fasy = tree_biomass(bsp_fasy, tp_fasy; age=70)
        @test bm_fasy.branch_dry == 0.0
        bm_fasy_hoch = tree_biomass(bsp_fasy, tp_fasy; age=70, branch_model=:hochbichler)
        @test bm_fasy_hoch.branch > 0.0

        # Kohlenstoff & Hektar-Skalierung
        @test total_carbon(bm_def, bsp_piab) ≈ 0.50 * total_biomass(bm_def) atol=1e-8
        bm_ha = stand_biomass(bsp_piab, tp, 450.0; age=60, scale=0.001)
        N = stem_density(450.0, tp)
        @test bm_ha.stem ≈ bm_def.stem * N * 0.001 atol=1e-6
    end

    # ==========================================================================
    # 4. NORMAL FOREST SIMULATION
    # ==========================================================================
    @testset "ForestSimulation" begin
        si = SiteSpec(:PiAb, 32.0)
        forest = createNormalForest(100, si)
        @test sum(forest.area) ≈ 1.0 atol=1e-8

        vInc, vThin, vHarv, vDist = nextYear!(forest, si, 0.01)
        @test sum(forest.area) ≈ 1.0 atol=1e-8
        @test vInc > 0.0
        @test vHarv > 0.0
        @test vDist == 0.0 # da pSurvive = 1.0
    end

    # ==========================================================================
    # 5. SOIL CARBON MODEL (YASSO20)
    # ==========================================================================
    @testset "SoilModel" begin
        s_params = initSoilParams!()
        @test length(s_params) >= 40

        th = get_yasso_theta()
        ssp = get_soil_species(:PiAb)
        bsp = get_biomass_species(:PiAb)

        # AWEN-Spaltensummen müssen 1.0 ergeben
        for col in 1:6
            @test sum(ssp.awen[:, col]) ≈ 1.0 atol=1e-8
        end
        @test sum(ssp.awen_fineroot) ≈ 1.0 atol=1e-8

        # Streufall & Gleichgewicht (Spin-up -> 1 Schritt im Gleichgewicht ändert nichts)
        tp = TaperProfile(:PiAb, 25.0, 26.3)
        bm = tree_biomass(bsp, tp; age=60)
        inf = litterfall(ssp, bsp, bm, 600, 580, 25.0) # in t C/ha
        @test !isempty(inf)

        avgT = [-1.5, 0.2, 4.1, 8.9, 13.8, 17.1, 18.9, 18.4, 14.3, 9.2, 3.6, -0.4]
        sumP = 850.0

        soil = soil_spinup(inf, avgT, sumP; theta=th)
        c0 = total_soil_carbon(soil)
        @test c0 > 0.0

        # Im stationären Gleichgewicht muss soil_step! den Vorrat exakt erhalten
        soil_step!(soil, inf, avgT, sumP; theta=th)
        @test total_soil_carbon(soil) ≈ c0 atol=1e-6
    end

end
