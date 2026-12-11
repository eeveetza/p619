classdef P619Tests < matlab.unittest.TestCase
    % P619Tests
    % Unit/regression tests for P619.
    %
    % From alastairUK/p619 (add_tests_correct_issues), adapted to the
    % function names of this implementation:
    %   atm_gaseous_attenuation        -> P619Tests.gaseousAttenuation (Attachment C
    %                                     set up as in tl_p619_single)
    %   ld_terrain                     -> terrain_obstruction_loss ('slant', 'knife-edge')
    %   p526_slant_path_diffraction    -> slant_path_terrain_loss (distances in km)
    %   p526_knife_edge_loss           -> knife_edge_loss
    %   p526_finite_width_screen_loss  -> finite_width_screen_loss
    %   'LdMethod'                     -> 'terrainMethod'
    % tl_p619_single is given 'ae' where a terrain profile is passed, so the
    % DN50 map of Rec. ITU-R P.452 is not needed. Tests that use Nwet need
    % the P.453-14 maps (see initiate_digital_maps.m).
    %
    % Run with: results = runtests('P619Tests')
    properties
        ITURP619
    end

    methods (TestClassSetup)
        function createP619Instance(testCase)
            % createP619Instance
            % Construct the P619 instance once for the test class.
            testCase.ITURP619 = P619;
        end
    end

    methods (Test)
        function tl_free_space(testCase)
            % tl_free_space
            % Validate free-space loss against expected values..
            T = readtable(P619Tests.dataFile('tl_free_space_cases.csv'));
            absTol = 1e-6;

            for i = 1:height(T)
                actual = testCase.ITURP619.tl_free_space(T.fGHz(i), T.dkm(i));
                msg = sprintf('Test failed for fGHz=%.6g, dkm=%.6g', T.fGHz(i), T.dkm(i));
                testCase.verifyEqual(actual, T.expected(i), 'AbsTol', absTol, msg);
            end
        end

        function co_and_cross_polar_attenuation(testCase)
            % co_and_cross_polar_attenuation
            % Validate co- and cross-polar attenuation outputs.
            T = readtable(P619Tests.dataFile('co_and_cross_polar_attenuation.csv'));
            absTol = 1e-6;

            for k = 1:height(T)
                xpd = T.XPD(k);
                [Across, Aco] = testCase.ITURP619.co_and_cross_polar_attenuation(xpd);

                msg = sprintf('Mismatch at XPD = %.6g dB', xpd);
                testCase.verifyEqual(Aco,    T.Aco_expected(k),    'AbsTol', absTol, msg);
                testCase.verifyEqual(Across, T.Across_expected(k), 'AbsTol', absTol, msg);
            end
        end

        function beam_spreading_loss_834_8(testCase)
            % beam_spreading_loss_834_8
            % Regression test for -8 beam spreading behaviour (|10*log10(B)|).

            obj = testCase.ITURP619;
            T = readtable(P619Tests.dataFile('beam_spreading_cases.csv'));
            absTol = 1e-9;

            for i = 1:height(T)
                actVal = obj.beam_spreading_loss(T.theta0_deg(i), T.h_km(i));
                testCase.verifyEqual(actVal, T.expected_p834_8(i), 'AbsTol', absTol);
            end
        end

        function beam_spreading_loss_834_9(testCase)
            % beam_spreading_los_834_9
            % Validate newer  definition (Abs = -10*log10(B)).

            obj = testCase.ITURP619;
            T = readtable(P619Tests.dataFile('beam_spreading_cases.csv'));
            absTol = 1e-9;

            for i = 1:height(T)
                actVal = obj.beam_spreading_loss_834_9(T.theta0_deg(i), T.h_km(i));
                testCase.verifyEqual(actVal, T.expected_p834_9(i), 'AbsTol', absTol);
            end
        end

        function p676d11_ga_specific_attenuation_validation(testCase)
            % Test: p676d11_ga_specific_attenuation_validation
            % Validate P.676-11 specific attenuation components returned by p676d11_ga()
            % (oxygen g0 and water vapour gw) against ITU validation sheet values.

            csvPath = fullfile(fileparts(mfilename('fullpath')), "testdata", ...
                "p676d11_ga_validation_specific_attenuation.csv");

            tbl = readtable(csvPath);

            req = ["f_GHz","p_hPa","rho_gm3","T_K", ...
                "expected_gamma0_dB_per_km","expected_gammaw_dB_per_km"];
            testCase.verifyTrue(all(ismember(req, string(tbl.Properties.VariableNames))), ...
                "CSV missing required columns.");

            absTol = 1e-8;

            for k = 1:height(tbl)
                f = tbl.f_GHz(k);
                p = tbl.p_hPa(k);
                rho = tbl.rho_gm3(k);
                T = tbl.T_K(k);

                exp_g0 = tbl.expected_gamma0_dB_per_km(k);
                exp_gw = tbl.expected_gammaw_dB_per_km(k);

                [g0, gw] = testCase.ITURP619.p676d11_ga(f, p, rho, T);

                msg = sprintf("Row %d: f=%.6g GHz, pdry=%.6g hPa, rho=%.6g g/m3, T=%.6g K", ...
                    k, f, p, rho, T);

                testCase.verifyEqual(g0, exp_g0, "AbsTol", absTol, msg + " (g0)");
                testCase.verifyEqual(gw, exp_gw, "AbsTol", absTol, msg + " (gw)");
            end
        end

        function p618_xpd_scaling_validation(testCase)
            % Test: p618_xpd_scaling_validation
            % Validate scaling of long-term XPD between frequencies/polarizations.
            T = readtable(P619Tests.dataFile('p618_xpd_scaling_cases.csv'));

            absTol = 1e-9;
            for k = 1:height(T)
                act = testCase.ITURP619.p618_xpd_scaling(T.xpd1_dB(k), T.f1_GHz(k), T.tau1_deg(k), T.f2_GHz(k), T.tau2_deg(k));
                msg = sprintf("Row %d: xpd1=%.6g dB, f1=%.6g GHz, tau1=%.6g deg, f2=%.6g GHz, tau2=%.6g deg", ...
                    k, T.xpd1_dB(k), T.f1_GHz(k), T.tau1_deg(k), T.f2_GHz(k), T.tau2_deg(k));
                testCase.verifyEqual(act, T.expected_xpd2_dB(k), "AbsTol", absTol, msg);
            end
        end

        function p618_hydrometeor_xpd_validation(testCase)
            % Test: p618_hydrometeor_xpd_validation
            % Validate P.618-14 cross-polarization discrimination
            % from rain statistics
            csvPath = fullfile(fileparts(mfilename('fullpath')), "testdata", ...
                "P618_14_XPD.csv");

            tbl = readtable(csvPath);

            req = ["f_GHz","P_percent","A_p","ElevationAngle_deg","PolarizationTiltAngle_deg","XPD_p"];
            testCase.verifyTrue(all(ismember(req, string(tbl.Properties.VariableNames))), ...
                "CSV missing required columns.");

            absTol = 1e-8;

            for k = 1:height(tbl)
                f = tbl.f_GHz(k);
                p = tbl.P_percent(k);
                A_p = tbl.A_p(k);
                ElevationAngle_deg = tbl.ElevationAngle_deg(k);
                PolarizationTiltAngle_deg = tbl.PolarizationTiltAngle_deg(k);

                if (ElevationAngle_deg > 60)
                    warning("Row %d: ElevationAngle_deg=%.6g exceeds model validity range (<=60 deg). Skipping.", ...
                        k, ElevationAngle_deg);
                    continue;
                end
                
                exp_XPD_p = tbl.XPD_p(k);

                [xpd] = testCase.ITURP619.p618_hydrometeor_xpd(f, p, A_p, PolarizationTiltAngle_deg, ElevationAngle_deg);
                msg = sprintf("Row %d: f=%.6g GHz, P=%.6g percent, A_p=%.6g, ElevationAngle_deg=%.6g, PolarizationTiltAngle_deg=%.6g", ...
                    k, f, p, A_p, ElevationAngle_deg, PolarizationTiltAngle_deg);

                testCase.verifyEqual(xpd, exp_XPD_p, "AbsTol", absTol, msg + " (XPD_p)");
            end
        end
        function beam_spreading_loss_834_9_random_approval(testCase)
            % beam_spreading_loss_834_9_random_approval
            % Approval-style CSV test for beam_spreading_loss_834_9().
            % - Generates deterministic random inputs (theta0_deg, h_km)
            % - Computes p834_9 results
            % - If approved CSV exists: compares against it
            % - If not: creates approved CSV
            % Files written under ./test_data next to this test file:
            %   beam_spreading_random_p834_9_approved.csv
            %   beam_spreading_random_p834_9_current.csv
        
            obj = testCase.ITURP619;
        
            seed = 12345;
            N = 1000;
        
            rng(seed, "twister");
            theta0_deg = 0.001 + (9.999 - 0.001) * rand(N, 1);
            h_km       = 0.0   + (4.999 - 0.0)   * rand(N, 1);
        
            p834_9 = zeros(N, 1);
            for i = 1:N
                p834_9(i) = obj.beam_spreading_loss_834_9(theta0_deg(i), h_km(i));
            end
        
            testDir = fileparts(which("P619Tests"));
            outDir = fullfile(testDir, "testdata");
            if exist(outDir, "dir") ~= 7
                mkdir(outDir);
            end
        
            approvedFile = fullfile(outDir, "beam_spreading_random_p834_9_approved.csv");
            currentFile  = fullfile(outDir, "beam_spreading_random_p834_9_current.csv");
        
            Tcur = table(theta0_deg, h_km, p834_9);
            writetable(Tcur, currentFile);
        
            if exist(approvedFile, "file") ~= 2
                writetable(Tcur, approvedFile);
                testCase.verifyTrue(true);
                return;
            end
        
            Tapp = readtable(approvedFile);
        
            req = ["theta0_deg","h_km","p834_9"];
            testCase.verifyTrue(all(ismember(req, string(Tapp.Properties.VariableNames))), ...
                "Approved CSV missing required columns.");
        
            testCase.verifyEqual(height(Tapp), height(Tcur), "Approved/current row count mismatch.");
        
            absTol = 1e-12;
            testCase.verifyEqual(Tcur.theta0_deg, Tapp.theta0_deg, "AbsTol", absTol, "theta0_deg mismatch.");
            testCase.verifyEqual(Tcur.h_km,       Tapp.h_km,       "AbsTol", absTol, "h_km mismatch.");
            testCase.verifyEqual(Tcur.p834_9,     Tapp.p834_9,     "AbsTol", absTol, "p834_9 mismatch.");
        end

        function get_interp2_Nwet_Annual_time_location_validation(testCase)
            % Test: get_interp2_Nwet_Annual_time_location_validation
            % Validates get_interp2_Nwet_Annual_time_location() against known values.
            csvPath = fullfile(fileparts(mfilename('fullpath')), "testdata", ...
                "P618_14_A_Scint.csv");

            tbl = readtable(csvPath);

            req = ["Lat_degN","Lon_degE","MedianNwet_P453"];
            testCase.verifyTrue(all(ismember(req, string(tbl.Properties.VariableNames))), ...
                "CSV missing required columns.");

            absTol = 1e-7;

            for k = 1:height(tbl)
                Lat_degN = tbl.Lat_degN(k);
                Lon_degE = tbl.Lon_degE(k);

                exp_MedianNwet = tbl.MedianNwet_P453(k);

                act_MedianNwet = testCase.ITURP619.get_interp2_Nwet_Annual_time_location(50.0, Lon_degE, Lat_degN);

                msg = sprintf("Row %d: Lat_degN=%.6g, Lon_degE=%.6g", ...
                    k, Lat_degN, Lon_degE);

                testCase.verifyEqual(act_MedianNwet, exp_MedianNwet, "AbsTol", absTol, msg);
            end
        end

        function tropospheric_scintillation_validation(testCase)
            % Test: tropospheric_scintillation_validation
            % Validates tropospheric_scintillation() against known values.
            csvPath = fullfile(fileparts(mfilename('fullpath')), "testdata", ...
                "P618_14_A_Scint_with_P619_Variation.csv");

            tbl = readtable(csvPath);

            req = ["f_GHz","ElevationAngle_deg","AntennaDiameter_m", ...
                   "AntennaEfficiency_h","p_percent","MedianNwet_P453","Ast_dB"];
            testCase.verifyTrue(all(ismember(req, string(tbl.Properties.VariableNames))), ...
                "CSV missing required columns.");

            absTol = 1e-7;

            for k = 1:height(tbl)
                f = tbl.f_GHz(k);
                ElevationAngle_deg = tbl.ElevationAngle_deg(k);
                AntennaDiameter_m = tbl.AntennaDiameter_m(k);
                AntennaEfficiency_h = tbl.AntennaEfficiency_h(k);
                p_percent = tbl.p_percent(k);
                MedianNwet_P453 = tbl.MedianNwet_P453(k);

                exp_Ast_dB = tbl.Ast_dB(k);

                Ga = 10.0*log10(AntennaEfficiency_h*((pi*AntennaDiameter_m*f*1e9)/3e8)^2);
                act_Ast_dB = testCase.ITURP619.tropospheric_scintillation(f, p_percent, MedianNwet_P453, ElevationAngle_deg, Ga);

                msg = sprintf("Row %d: f=%.6g, ElevationAngle_deg=%.6g", ...
                    k, f, ElevationAngle_deg);

                testCase.verifyEqual(act_Ast_dB, exp_Ast_dB, "AbsTol", absTol, msg);
            end
        end

        function p452_path_profile_approval(testCase)
            % p452_path_profile_approval
            % Generates deterministic random path profiles and calculates
            % horizon parameters using P619.p452_path_profile.
            %
            % Outputs a CSV compatible with the C++ Rec452Tests reader:
            % ID, h_ts, ae, Expected_Theta, Expected_Dist, NumPoints, d0, h0, d1, h1...
            
            obj = testCase.ITURP619;
            
            % 1. Setup Deterministic Randomness
            seed = 54321;
            rng(seed, "twister");
            
            num_tests = 500;
            
            % 2. Setup File Paths
            testDir = fileparts(which('P619Tests'));
            outDir = fullfile(testDir, 'testdata');
            if exist(outDir, 'dir') ~= 7
                mkdir(outDir);
            end
            
            approvedFile = fullfile(outDir, 'p452_horizon_approved.csv');
            currentFile  = fullfile(outDir, 'p452_horizon_current.csv');
            
            % 3. Generate Data and Write to Current File
            fid = fopen(currentFile, 'w');
            % Use onCleanup to ensure file closes even if test fails midway
            c = onCleanup(@() fclose(fid));
            
            % Header matching C++ reader expectation
            fprintf(fid, 'ID,h_ts,ae,Expected_Theta,Expected_Dist,NumPoints,ProfileData\n');
            
            for i = 1:num_tests
                % --- Generate Inputs ---
                
                % Number of points (between 5 and 100)
                n = randi([5, 100]);
                
                % Total distance (10km to 200km)
                d_total = 10 + (190 * rand());
                
                % Create distance vector (uniform spacing)
                d = linspace(0, d_total, n);
                
                % Create height vector (random terrain 0-500m with a random hill)
                % This ensures the horizon isn't always the last point
                base_h = 500 * rand(1, n);
                hill_center = randi([2, n-1]);
                hill_height = 200 * rand();
                % Gaussian hill
                h = base_h + hill_height * exp(-((1:n) - hill_center).^2 / 10);
                
                % Tx Height (amsl)
                h_ts = h(1) + 10 + (50 * rand()); 
                
                % Effective Earth Radius (standard to super-refractive)
                ae = 6371 * (1 + 3 * rand()); 
                
                % --- Calculate (The Oracle) ---
                [d_hoz, th_hoz] = obj.p452_path_profile(d, h, h_ts, ae);
                
                % Handle potential empty returns (though unlikely with this generation)
                if isempty(d_hoz), d_hoz = 0; end
                if isempty(th_hoz), th_hoz = 0; end
                
                % --- Write Row ---
                % Fixed columns
                fprintf(fid, '%d,%.6f,%.6f,%.6f,%.6f,%d', i, h_ts, ae, th_hoz, d_hoz, n);
                
                % Variable profile columns (d, h pairs)
                for k = 1:n
                    fprintf(fid, ',%.6f,%.6f', d(k), h(k));
                end
                fprintf(fid, '\n');
            end
            
            % Force close before reading back
            clear c; 
            
            % 4. Approval Logic
            if exist(approvedFile, 'file') ~= 2
                % If approved file doesn't exist, create it from current
                copyfile(currentFile, approvedFile);
                warning('Approved file did not exist. Created: %s', approvedFile);
                testCase.verifyTrue(true);
                return;
            end
            
            % Read both files as text to ensure exact match. Line endings
            % are ignored: git may check the approved file out with CRLF
            % (core.autocrlf) while fprintf writes LF.
            currentText = strrep(fileread(currentFile), sprintf('\r\n'), newline);
            approvedText = strrep(fileread(approvedFile), sprintf('\r\n'), newline);
            
            % Verify
            testCase.verifyEqual(currentText, approvedText, ...
                'Generated horizon data does not match the approved file. Logic may have changed.');
        end


        function p835_reference_atmosphere_validation(testCase)
            testCase.p835_profile_validation_helper('p835_reference_atmosphere.csv', 1);
        end
        function p835_low_latitude_annual_reference_validation(testCase)
            testCase.p835_profile_validation_helper('p835_low_latitude_annual_reference.csv', 2);
        end
        function p835_mid_latitude_summer_reference_validation(testCase)
            testCase.p835_profile_validation_helper('p835_mid_latitude_summer_reference.csv', 31);
        end
        function p835_mid_latitude_winter_reference_validation(testCase)
            testCase.p835_profile_validation_helper('p835_mid_latitude_winter_reference.csv', 32);
        end
        function p835_high_latitude_summer_reference_validation(testCase)
            testCase.p835_profile_validation_helper('p835_high_latitude_summer_reference.csv', 41);
        end
        function p835_high_latitude_winter_reference_validation(testCase)
            testCase.p835_profile_validation_helper('p835_high_latitude_winter_reference.csv', 42);
        end

        function atm_gaseous_attenuation_validation(testCase)
            % Test: atm_gaseous_attenuation_validation
            % Validates atm_gaseous_attenuation() against known values.

            absTol = 1e-6;

            cases = [ ...
                struct('fGHz', 28, 'e2sflag', true, 'He', 0.0, 'Hs', 35786.0, 'phi_e', 30.0, 'phi_s', 82.4772, 'Dphi', 3, 'atm_type', 1, 'exp_Ag', 0.47081173           ), ...
                struct('fGHz', 28, 'e2sflag', true, 'He', 1.3, 'Hs', 8.0,     'phi_e', 30.0, 'phi_s', 30.0897, 'Dphi', 3, 'atm_type', 1, 'exp_Ag', 0.243762112362186    ), ...
                struct('fGHz', 28, 'e2sflag', true, 'He', 1.3, 'Hs', 100.0,   'phi_e', 30.0, 'phi_s', 31.4560, 'Dphi', 3, 'atm_type', 1, 'exp_Ag', 0.277441106045681    ), ...
                struct('fGHz', 28, 'e2sflag', true, 'He', 0.0, 'Hs', 35786.0, 'phi_e', 90.0, 'phi_s', 90.0,    'Dphi', 3, 'atm_type', 1, 'exp_Ag', 0.23565561185908993    ), ...
            ];

            for k = 1:numel(cases)
                c = cases(k);
                Ag  = P619Tests.gaseousAttenuation(testCase.ITURP619, c.fGHz, c.e2sflag, c.He, c.Hs, c.phi_e, c.phi_s, c.Dphi, c.atm_type);
                msg = sprintf('Case %d: fGHz=%.6g, e2sflag=%d, He=%.6g km, Hs=%.6g km, phi_e=%.6g deg, phi_s=%.6g deg, Dphi=%.6g deg, atm_type=%d', ...
                    k, c.fGHz, c.e2sflag, c.He, c.Hs, c.phi_e, c.phi_s, c.Dphi, c.atm_type);
                testCase.verifyEqual(Ag, c.exp_Ag, 'AbsTol', absTol, msg);
            end
        end

        function atm_gaseous_attenuation_s2E_off_nadir(testCase)
            % Test: atm_gaseous_attenuation_s2E_off_nadir
            % Descending ray (ITU-R P.619-6 Sec C.4): Steps 4-6 must run for
            % off-nadir paths too, not only for phi_s = -90. The reverse of
            % an ascending path in atm_gaseous_attenuation_validation must
            % give (nearly) the same attenuation.

            obj = testCase.ITURP619;

            % Nadir and just off nadir: same as the zenith ascending case
            Ag_zenith = 0.23565561185908993;
            Ag = P619Tests.gaseousAttenuation(obj, 28, false, 0.0, 35786.0, 90.0, -90.0, 3, 1);
            testCase.verifyEqual(Ag, Ag_zenith, 'AbsTol', 1e-6, 'Nadir descending ray');
            Ag = P619Tests.gaseousAttenuation(obj, 28, false, 0.0, 35786.0, 90.0, -89.99, 3, 1);
            testCase.verifyEqual(Ag, Ag_zenith, 'AbsTol', 1e-4, 'Off-nadir descending ray, phi_s = -89.99 deg');

            % 30 deg at the earth station; reverse of the ascending case
            Ag_up = 0.47081173;
            Ag = P619Tests.gaseousAttenuation(obj, 28, false, 0.0, 35786.0, 30.0, -82.4772, 3, 1);
            testCase.verifyLessThan(Ag, 1e3, 'Descending ray returned the stop value');
            testCase.verifyEqual(Ag, Ag_up, 'RelTol', 5e-3, 'Descending ray, phi_e = 30 deg');
        end

        function atm_gaseous_attenuation_E2s_case2(testCase)
            % Test: atm_gaseous_attenuation_E2s_case2
            % Ascending ray with a negative earth-station elevation
            % (ITU-R P.619-6 Sec C.5 Case 2) must run, give a finite value,
            % and grow as the ray dips further into denser air.

            obj = testCase.ITURP619;
            f = 28; He = 3.0; Hs = 100.0; Dphi = 360; atm_type = 1;

            Ag0  = P619Tests.gaseousAttenuation(obj, f, true, He, Hs,  0.0, 0, Dphi, atm_type);
            Ag05 = P619Tests.gaseousAttenuation(obj, f, true, He, Hs, -0.5, 0, Dphi, atm_type);
            Ag10 = P619Tests.gaseousAttenuation(obj, f, true, He, Hs, -1.0, 0, Dphi, atm_type);

            testCase.verifyLessThan(Ag10, 1e3, 'Case 2 returned the stop value');
            testCase.verifyGreaterThan(Ag05, Ag0, 'phi_e = -0.5 deg should exceed phi_e = 0');
            testCase.verifyGreaterThan(Ag10, Ag05, 'phi_e = -1 deg should exceed phi_e = -0.5 deg');
        end

        function solve45_satisfies_eq45(testCase)
            % Test: solve45_satisfies_eq45
            % Hmin from solve45 must satisfy equation (45) of ITU-R P.619-6:
            % (Re + Hmin) n(Hmin) = (Re + He) n(He) cos(phi_e)

            obj = testCase.ITURP619;
            Re = 6371; He = 3.0; atm_type = 1;

            for phi_e = [-0.5, -1.0]
                Hmin = obj.solve45(He, phi_e, atm_type);
                [~, ~, ~, nmin] = obj.p835_std_atm_profiles(Hmin, atm_type);
                [~, ~, ~, ne]   = obj.p835_std_atm_profiles(He, atm_type);
                testCase.verifyGreaterThan(Hmin, 0);
                testCase.verifyLessThan(Hmin, He);
                testCase.verifyEqual((Re + Hmin) * nmin, (Re + He) * ne * cosd(phi_e), 'RelTol', 1e-9, ...
                    sprintf('Eq (45) for phi_e = %g deg', phi_e));
            end

            % A ray that would meet the Earth: alastairUK proposed that
            % solve45 stops with an error. Here solve45 returns the negative
            % Hmin, and Attachment C reports that no path exists with the
            % same stop value (1e20) as its other stop conditions.
            Hmin = obj.solve45(0.1, -1.0, atm_type);
            testCase.verifyLessThan(Hmin, 0);
            s = warning('off', 'all');
            Ag = P619Tests.gaseousAttenuation(obj, 28, true, 0.1, 100, -1.0, 0, 360, atm_type);
            warning(s);
            testCase.verifyEqual(Ag, 1e20);
        end

        function straight_line_e2s_geometry(testCase)
            % Test: straight_line_e2s_geometry
            % ITU-R P.619-6 Attachment A, Eq (21), (23), (24) with the atan2
            % reading of KI-P619-6-004: theta_0 is the elevation (90 deg
            % overhead) and psi the bearing east of true North.
            % Expected values computed independently from Eq (18)-(24).

            obj = testCase.ITURP619;

            % Hs, Ht, phi_s, phi_t, delta, Dts, theta_0, psi
            cases = [ ...
                35786, 0,   0,  45,   0, 37920.570060060534, 38.177127096682, 180.000000000000; ...
                35786, 0,   0,   0,  20, 36235.794165990119, 66.552484483973,  90.000000000000; ...
                35786, 0,   0,  45, -20, 38221.412136687832, 34.485306860349, 207.236313475171; ...
                 1000, 0,  10,   0,   0,  1557.843160768778, 34.752345100410,   0.000000000000; ...
                35786, 0.5, 0, -30,  40, 38228.500832853446, 34.396730924945,  59.210266971168; ...
            ];

            for k = 1:size(cases, 1)
                c = cases(k, :);
                [Dts, theta_0, psi] = obj.straight_line_e2s(c(1), c(2), c(3), c(4), c(5));
                msg = sprintf('Case %d: Hs=%g, Ht=%g, phi_s=%g, phi_t=%g, delta=%g', k, c(1:5));
                testCase.verifyEqual(Dts,     c(6), 'AbsTol', 1e-6, [msg ' (Dts)']);
                testCase.verifyEqual(theta_0, c(7), 'AbsTol', 1e-9, [msg ' (theta_0)']);
                testCase.verifyEqual(psi,     c(8), 'AbsTol', 1e-9, [msg ' (psi)']);
            end

            % Satellite straight overhead
            [~, theta_0, ~] = obj.straight_line_e2s(35786, 0, 0, 0, 0);
            testCase.verifyEqual(theta_0, 90, 'AbsTol', 1e-9, 'Overhead (theta_0)');
        end

        function tl_dtb_eq13b(testCase)
            % Test: tl_dtb_eq13b
            % ITU-R P.619-6 Sec 2.6, Eq (13)-(13e) with the 0.198 constant of
            % Eq (13b). theta'' < 0, so A_ds = 0 and L_dtb = Ld + A(p).
            % Expected value computed independently; with 0.195 it would
            % be 6.533074968294637.

            obj = testCase.ITURP619;
            Ldtb = obj.tl_dtb(0.1, 1, 50, 0.5, 10, 20);
            testCase.verifyEqual(Ldtb, 6.533084748287067, 'AbsTol', 1e-9);

            % p >= beta: L_dtb = Ld
            Ldtb = obj.tl_dtb(0.1, 50, 50, 0.5, 10, 20);
            testCase.verifyEqual(Ldtb, 20, 'AbsTol', 1e-12);
        end

        function tl_p619_single_eq14(testCase)
            % Test: tl_p619_single_eq14
            % ITU-R P.619-6 Sec 3.1, Eq (14): Lb includes L_dtb(p1), and
            % the scintillation time percentage p2 may range over
            % 0.001% to 99.999% (Attachment D, D.1).

            obj = testCase.ITURP619;

            fGHz = 10; dkm = 100; e2sflag = true; p1 = 50;
            He = 0; Hs = 100; phi_e = 90; phi_s = 90; Dphi = 2; atm_type = 1;
            lat_s = 45; lat_e = 45; lon_s = 9; lon_e = 9;   % space station overhead
            Ga = 20;
            d = [0, 25, 50]; h = [0, 0, 0];

            calc = @(p2, varargin) obj.tl_p619_single(fGHz, dkm, e2sflag, p1, He, Hs, phi_e, phi_s, Dphi, ...
                atm_type, lat_s, lat_e, lon_s, lon_e, p2, Ga, d, h, 'ae', 8500, varargin{:});

            % Default Ld = 0 gives L_dtb = 0, and Lb is the sum of Eq (14)
            L = calc(50);
            testCase.verifyEqual(L.Ldtb, 0, 'AbsTol', 1e-12);
            testCase.verifyEqual(L.Lb, L.Lbfs + L.Ax + L.Ag + L.Abs + L.Ast + L.Ldtb, 'AbsTol', 1e-9);

            % p1 = 50% is above beta at 45 deg latitude, so L_dtb = Ld
            L5 = calc(50, 'Ld', 5);
            testCase.verifyEqual(L5.Ldtb, 5, 'AbsTol', 1e-12);
            testCase.verifyEqual(L5.Lb - L.Lb, 5, 'AbsTol', 1e-9);

            % p2 outside the 0.1%-99% range of the Nwet maps is accepted
            for p2 = [0.001, 0.01, 99.5, 99.999]
                Lp = calc(p2);
                testCase.verifyTrue(isreal(Lp.Ast) && isfinite(Lp.Ast), sprintf('Ast for p2 = %g%%', p2));
            end
        end

        function atm_gaseous_attenuation_E2s_zenith_skip(testCase)
            % Test: atm_gaseous_attenuation_E2s_zenith_skip
            % ITU-R P.619-6 Sec C.5 Case 1 skips Steps 1-3 when phi_e = 90
            % (KI-P619-6-009), whatever phi_s is, and applies the beamwidth
            % test otherwise, even when phi_s = 90.

            obj = testCase.ITURP619;
            Ag_zenith = 0.23565561185908993;

            for phi_s = [-90, 80, 90]
                Ag = P619Tests.gaseousAttenuation(obj, 28, true, 0.0, 35786.0, 90.0, phi_s, 3, 1);
                testCase.verifyEqual(Ag, Ag_zenith, 'AbsTol', 1e-6, sprintf('phi_e = 90, phi_s = %g', phi_s));
            end

            % phi_e = 30 arrives at about 82.48 deg at GEO, outside 90 +/- 1.5
            Ag = P619Tests.gaseousAttenuation(obj, 28, true, 0.0, 35786.0, 30.0, 90.0, 3, 1);
            testCase.verifyEqual(Ag, 1e20, 'phi_e = 30, phi_s = 90 should fail the beamwidth test');
        end

        function atm_gaseous_attenuation_out_of_reach(testCase)
            % Test: atm_gaseous_attenuation_out_of_reach
            % A GEO beam at -10 deg cannot reach the Earth: the argument of
            % Eq (35) exceeds 1 and the procedure stops with a real value.

            obj = testCase.ITURP619;
            Ag = P619Tests.gaseousAttenuation(obj, 28, false, 0.0, 35786.0, 30.0, -10.0, 3, 1);
            testCase.verifyTrue(isreal(Ag), 'Ag must be real');
            testCase.verifyEqual(Ag, 1e20);
        end

        function faraday_labels(testCase)
            % Test: faraday_labels
            % ITU-R P.619-6 Eq (3a), (3b) with the labels corrected by
            % KI-P619-6-003: cross-polar -20 log sin(theta_F), co-polar
            % -20 log cos(theta_F). Both Faraday functions must agree.

            obj = testCase.ITURP619;
            f = 3; Bav = 5e-5;
            NT = 0.5 * f^2 / (2.36e-14 * Bav);     % gives theta_F = 0.5 rad, Eq (4)
            thetaF = 2.36e-14 * Bav * NT / f^2;

            [Ax, Ac] = obj.faraday_co_and_cross_polar_attenuation(f, Bav, NT);
            testCase.verifyEqual(Ax, -20*log10(sin(thetaF)), 'AbsTol', 1e-12, 'Cross-polar');
            testCase.verifyEqual(Ac, -20*log10(cos(thetaF)), 'AbsTol', 1e-12, 'Co-polar');

            [Ax2, Ac2] = obj.faraday_co_and_cross_polar_attenuation2(f, Bav, NT);
            testCase.verifyEqual(Ax, Ax2, 'AbsTol', 1e-9, 'Cross-polar, the two functions');
            testCase.verifyEqual(Ac, Ac2, 'AbsTol', 1e-9, 'Co-polar, the two functions');
        end

        function tl_p619_single_faraday_10GHz(testCase)
            % Test: tl_p619_single_faraday_10GHz
            % Faraday rotation is ignored at or above 10 GHz (ITU-R P.619-6
            % Sec 2.2, 2.2.2) and used below it.

            obj = testCase.ITURP619;
            Bav = 5e-5; NT = 1e16;
            calc = @(fGHz) obj.tl_p619_single(fGHz, 100, true, 50, 0, 100, 90, 90, 2, 1, ...
                45, 45, 9, 9, 50, 20, [0, 25, 50], [0, 0, 0], 'ae', 8500, 'xpdMode', 'faraday', 'Bav', Bav, 'NT', NT);

            L = calc(10);
            testCase.verifyEqual(L.Ax, 0, 'At 10 GHz Faraday rotation is ignored');

            f = 5;
            L = calc(f);
            thetaF = 2.36e-14 * Bav * NT / f^2;
            testCase.verifyEqual(L.Ax, -20*log10(sin(thetaF)), 'RelTol', 1e-9, 'At 5 GHz');
        end

        function tl_p619_single_scintillation_below_10GHz(testCase)
            % Test: tl_p619_single_scintillation_below_10GHz
            % Eq (14) of ITU-R P.619-6 uses ionospheric scintillation below
            % 10 GHz. It is not implemented (Rec. ITU-R P.531), so A_s = 0
            % there with a warning, and the tropospheric term is not
            % substituted. From 10 GHz the tropospheric term is used.

            obj = testCase.ITURP619;
            p2 = 1;   % short-term percentage, where A_s is not zero
            calc = @(fGHz) obj.tl_p619_single(fGHz, 100, true, 50, 0, 100, 90, 90, 2, 1, ...
                45, 45, 9, 9, p2, 20, [0, 25, 50], [0, 0, 0], 'ae', 8500);

            for f = [3, 5, 9.99]
                lastwarn('');
                L = calc(f);
                testCase.verifyEqual(L.Ast, 0, sprintf('A_s at %g GHz', f));
                testCase.verifySubstring(lastwarn, 'P.531', sprintf('Warning at %g GHz', f));
            end

            for f = [10, 20]
                lastwarn('');
                L = calc(f);
                testCase.verifyNotEqual(L.Ast, 0, sprintf('A_s at %g GHz', f));
                testCase.verifyFalse(contains(lastwarn, 'P.531'), sprintf('No P.531 warning at %g GHz', f));
            end
        end

        function attachment_b_range_and_vectors(testCase)
            % Test: attachment_b_range_and_vectors
            % fs2apparent and apparent2fs accept vectors, warn outside
            % -1 <= theta_0 <= 10 deg (ITU-R P.619-6 Attachment B), and are
            % silent inside it.

            obj = testCase.ITURP619;
            theta_0 = [-1, 0, 5, 10];
            Ht = 0.5;

            lastwarn('');
            theta = obj.fs2apparent(theta_0, Ht);
            testCase.verifyEmpty(lastwarn, 'fs2apparent warned inside the range');
            testCase.verifySize(theta, size(theta_0));
            for k = 1:numel(theta_0)
                testCase.verifyEqual(theta(k), obj.fs2apparent(theta_0(k), Ht), 'AbsTol', 1e-12);
            end

            back = obj.apparent2fs(theta, Ht);
            testCase.verifySize(back, size(theta_0));

            lastwarn('');
            obj.fs2apparent(-2, Ht);
            testCase.verifyNotEmpty(lastwarn, 'fs2apparent did not warn for theta_0 = -2');

            lastwarn('');
            obj.apparent2fs(-2, 0);
            testCase.verifyNotEmpty(lastwarn, 'apparent2fs did not warn for a result below -1 deg');
        end

        function test_precipitation_scatter_limits(testCase)
            % Test: test_precipitation_scatter_limits
            % ITU-R P.619-6 Attachment F, as amended in the draft revision:
            % r1 <= r2, a scatter angle in (0, 180) deg, outside 10-90 deg
            % the test is not applicable and a full calculation is required
            % (Issue 3.31), and no scattered power without rain (Eq (64)
            % gives -Inf, not an error).

            obj = testCase.ITURP619;
            Pint = -100; f = 20; r1 = 100; r2 = 200; Ptx = 100; G = 10; dtx = 10; drx = 10;
            [g0, gw] = obj.p676d11_ga(f, 1015, 3, 300);
            Ag_tx = (g0 + gw) * dtx; Ag_rx = (g0 + gw) * drx; Grx = 0;
            cyl = 1; theta_path = 10; R_rain = 1; tau = 0;

            calc = @(r1, r2, theta, R) obj.test_precipitation_scatter(Pint, f, r1, r2, Ptx, G, dtx, drx, ...
                Ag_tx, Ag_rx, Grx, cyl, theta, theta_path, R, tau);

            testCase.verifyError(@() calc(r2, r1, 30, R_rain), ?MException, 'r1 > r2');
            testCase.verifyError(@() calc(r1, r2, 0, R_rain), ?MException, 'theta = 0');

            lastwarn('');
            calc(r1, r2, 30, R_rain);
            testCase.verifyEmpty(lastwarn, 'Warned inside 10-90 deg');

            lastwarn('');
            [full, o] = calc(r1, r2, 5, R_rain);
            testCase.verifyNotEmpty(lastwarn, 'No warning for theta = 5 deg');
            testCase.verifyTrue(full, 'Outside 10-90 deg a full calculation is required');
            testCase.verifyFalse(o.applicable, 'Test reported as applicable at 5 deg');

            testCase.verifyFalse(calc(r1, r2, 30, 0), 'No rain should give no scatter');
        end

        function test_precipitation_scatter_grx_and_ag(testCase)
            % Test: test_precipitation_scatter_grx_and_ag
            % Draft revision of P.619-6, Eq (61) and (67): the gain Grx of
            % the interfered-with antenna adds to Ptxs (Issue 3.28), and the
            % gaseous attenuations Ag_tx, Ag_rx subtract from S and Ptxs
            % (Issue 3.29). A tilt of 0 or 90 deg equals the horizontal or
            % vertical polarization of Rec. ITU-R P.838.

            obj = testCase.ITURP619;
            args = {-120, 14.25, 150, 300, 10, 45, 6, 10};
            tail = {1, 30, 10, 50};
            [~, o0] = obj.test_precipitation_scatter(args{:}, 0, 0, 0, tail{:}, 0);
            [~, o1] = obj.test_precipitation_scatter(args{:}, 0, 0, 40, tail{:}, 0);
            testCase.verifyEqual(o1.Ptxs - o0.Ptxs, 40, 'AbsTol', 1e-12, 'Grx');
            [~, o2] = obj.test_precipitation_scatter(args{:}, 1.5, 0.7, 0, tail{:}, 0);
            testCase.verifyEqual(o0.S - o2.S, 1.5, 'AbsTol', 1e-12, 'Ag_tx in S');
            testCase.verifyEqual(o0.Ptxs - o2.Ptxs, 2.2, 'AbsTol', 1e-12, 'Ag_tx and Ag_rx in Ptxs');
            [gh, ~] = obj.specific_rain_attenuation_p838(50, 14.25, 10*pi/180, 0);
            [gv, ~] = obj.specific_rain_attenuation_p838(50, 14.25, 10*pi/180, 1);
            [~, oh] = obj.test_precipitation_scatter(args{:}, 0, 0, 0, tail{:}, 0);
            [~, ov] = obj.test_precipitation_scatter(args{:}, 0, 0, 0, tail{:}, 90);
            testCase.verifyEqual(oh.gamma_r, gh, 'RelTol', 1e-12, 'tau = 0');
            testCase.verifyEqual(ov.gamma_r, gv, 'RelTol', 1e-12, 'tau = 90');
        end

        function gaseous_attenuation_slant_attachment_c(testCase)
            % Test: gaseous_attenuation_slant_attachment_c
            % Ag,tx and Ag,rx of Attachment F are computed with Attachment C
            % between the common volume and the station (draft revision,
            % Issue 3.29). The helper must equal Ag of tl_p619_single for the
            % same ray, and the GSO example of Issue 3.29 gives about 0.21 dB
            % at 20 GHz (gamma_g*d would give thousands of dB).

            obj = testCase.ITURP619;
            L = obj.tl_p619_single(20, [], true, 50, 0.5, 35786, 30, [], 360, 1, 0, 46.95, 0, 7.44, 50, 40);
            testCase.verifyEqual(obj.gaseous_attenuation_slant(20, 0.5, 35786, 30), L.Ag, 'RelTol', 1e-12);
            testCase.verifyEqual(obj.gaseous_attenuation_slant(20, 2, 35786, 30.8), 0.21, 'AbsTol', 0.005);
            testCase.verifyError(@() obj.gaseous_attenuation_slant(20, 2, 1, 30), ?MException, 'H2 <= H1');
        end

        function faraday_magnitudes(testCase)
            % Test: faraday_magnitudes
            % Draft revision of P.619-6, Eq (3a), (3b) with |cos|, |sin|
            % (Issue 3.6): real attenuations for theta_F > pi/2, and the two
            % Faraday functions agree.

            obj = testCase.ITURP619;
            f = 0.2; Bav = 5e-5; NT = 1e17;           % theta_F = 2.95 rad, cos < 0
            thetaF = 2.36e-14 * Bav * NT / f^2;
            [Ax, Ac] = obj.faraday_co_and_cross_polar_attenuation(f, Bav, NT);
            testCase.verifyTrue(isreal(Ax) && isreal(Ac), 'Complex attenuation');
            testCase.verifyEqual(Ax, -20*log10(abs(sin(thetaF))), 'AbsTol', 1e-12);
            testCase.verifyEqual(Ac, -20*log10(abs(cos(thetaF))), 'AbsTol', 1e-12);
            [Ax2, Ac2] = obj.faraday_co_and_cross_polar_attenuation2(f, Bav, NT);
            testCase.verifyEqual(Ax2, Ax, 'AbsTol', 1e-9);
            testCase.verifyEqual(Ac2, Ac, 'AbsTol', 1e-9);
        end

        function p526_knife_edge_loss_eq31(testCase)
            % Test: p526_knife_edge_loss_eq31
            % ITU-R P.526-16 Sec 4.1, Eq (31), zero for nu <= -0.78.
            % Expected values computed independently.

            obj = testCase.ITURP619;
            nu  = [-2, -0.78, -0.7, 0, 1, 2.4];
            expected = [0, 0, 0.536124386675988, 6.032852208563606, 13.925728934959924, 20.539266129732031];
            testCase.verifyEqual(obj.knife_edge_loss(nu), expected, 'AbsTol', 1e-12);
        end

        function p526_slant_path_method(testCase)
            % Test: p526_slant_path_method
            % ITU-R P.526-16 Sec 4.6 on profiles given relative to the
            % direct ray (x along it, y perpendicular, metres), 10 GHz.
            % Expected values computed independently from Eq (26), (31),
            % (68)-(70) with the terrain raised by sqrt(lambda d1 / pi).

            obj = testCase.ITURP619;
            f = 10;

            % name, x, y, Leb, J, Le, nu
            cases = { ...
                'single wall',  1000,              10,          34.730156939193009, 21.152285689760639, 37.360721639857395,  2.582882479704224; ...
                'clear path',   1000,              -5,           0,                  0,                  0,                 -1.291441239852112; ...
                'grazing',      [500 1000 2000],   [-1 -2 -3],   9.625308061691941,  2.991879449676317,  9.625308061691941, -0.365274743281356; ...
                'two hills',    [800 1500 3000],   [6 12 -20],  34.748752010542404, 20.981397414925521, 37.437602456289781,  2.530697656339951; ...
            };

            for k = 1:size(cases, 1)
                [name, x, y] = cases{k, 1:3};
                [Leb, o] = obj.slant_path_terrain_loss(f, x/1000, y);    % distances in km
                testCase.verifyEqual(Leb,  cases{k, 4}, 'AbsTol', 1e-9, [name ' (Leb)']);
                testCase.verifyEqual(o.J,  cases{k, 5}, 'AbsTol', 1e-9, [name ' (J)']);
                testCase.verifyEqual(o.Le, cases{k, 6}, 'AbsTol', 1e-9, [name ' (Le)']);
                testCase.verifyEqual(o.nu, cases{k, 7}, 'AbsTol', 1e-9, [name ' (nu)']);
            end

            % No terrain at all
            [Leb, o] = obj.slant_path_terrain_loss(f, [], []);
            testCase.verifyEqual([Leb, o.J, o.Le], [0, 0, 0]);
            testCase.verifyEqual(o.nu, -Inf);
        end

        function slant_path_terrain_profile_frames(testCase)
            % Test: slant_path_terrain_profile_frames
            % ITU-R P.619-6 Attachment E ray and the rotation into the
            % direct-ray frame. Expected values computed independently.

            obj = testCase.ITURP619;

            % Traced ray, apparent elevation 0.5 deg from sea level: after
            % one 1 km step Hr = 0.5 deg in rad (km), Eq (56)
            [x, y] = obj.slant_path_terrain_profile(0, 0.5, [0, 1], [0, 0]);
            testCase.verifyEqual(x, 999.961924997367532, 'AbsTol', 1e-6);
            testCase.verifyEqual(y, -8.726313976022007, 'AbsTol', 1e-6);

            % Straight ray, 12 deg (Eq (59)), station at 10 m
            [x, y] = obj.slant_path_terrain_profile(0.01, 12, [0, 0.5, 1.0, 1.5], [0, 0, 250, 0]);
            testCase.verifyEqual(x, [486.99060419937, 1028.030089492647, 1465.1055708583337], 'AbsTol', 1e-6);
            testCase.verifyEqual(y, [-113.75651282260475, 26.766967732805902, -321.82173489146027], 'AbsTol', 1e-6);

            % Zenith path over flat terrain: nothing in front of the ray
            [x, y] = obj.slant_path_terrain_profile(0, 90, [0, 1, 2], [0, 0, 0]);
            testCase.verifyEmpty(x);
            testCase.verifyEmpty(y);
        end

        function ld_terrain_methods(testCase)
            % Test: ld_terrain_methods
            % L_d from a terrain profile, theta_0 = 12 deg (refraction
            % negligible, so theta = theta_0), 10 GHz: the slant-path method
            % of P.526-16 Sec 4.6, and the single knife edge of P.619-6
            % Sec 2.6 (P.526-16 Sec 4.1 J(nu), nu from Eq (12a) with h
            % measured vertically above the ray, as in Fig. 9).

            obj = testCase.ITURP619;
            d = [0, 0.5, 1.0, 1.5]; h = [0, 0, 250, 0];

            Ld = obj.terrain_obstruction_loss(10, 0.01, 12, d, h);
            testCase.verifyEqual(Ld, 43.419041284125221, 'AbsTol', 1e-9, 'slant (default)');

            [Ld, o] = obj.terrain_obstruction_loss(10, 0.01, 12, d, h, 'slant');
            testCase.verifyEqual([Ld, o.J, o.Le], [43.419041284125221, 29.514000880660653, 51.279013182902382], 'AbsTol', 1e-9);

            % Ray at 1 km: 10 m + 1000 tan(12 deg) m + curvature (Eq (59)),
            % so the 250 m peak is 27.36 m above it and nu = 7.0682.
            % Expected value computed independently; ivica/dev gives the same.
            Ld = obj.terrain_obstruction_loss(10, 0.01, 12, d, h, 'knife-edge');
            testCase.verifyEqual(Ld, 29.82742548840762, 'AbsTol', 1e-9, 'knife-edge');

            % Clear terrain gives no loss
            testCase.verifyEqual(obj.terrain_obstruction_loss(10, 0.01, 12, d, [0, 0, 0, 0]), 0);
        end

        function tl_p619_single_computed_ld(testCase)
            % Test: tl_p619_single_computed_ld
            % tl_p619_single computes L_d from the profile unless 'Ld' is
            % given, using the method chosen by 'terrainMethod'. A GEO
            % satellite on the same meridian seen from 45N is at about
            % 38 deg, so a 1000 m ridge 1 km away obstructs the ray.

            obj = testCase.ITURP619;
            fGHz = 20; He = 0.01; lat_e = 45; lon_e = 9;
            d = [0, 0.5, 1.0, 1.5]; h = [0, 0, 1000, 0];

            calc = @(varargin) obj.tl_p619_single(fGHz, 38000, true, 50, He, 35786, 38.18, 0, 360, 1, ...
                0, lat_e, lon_e, lon_e, 50, 40, d, h, 'ae', 8500, varargin{:});

            [~, theta_0, ~] = obj.straight_line_e2s(35786, He, 0, lat_e, 0);
            % theta_0 is about 38 deg: refraction is negligible (above 10 deg
            % the apparent elevation is theta_0)

            L = calc();
            testCase.verifyGreaterThan(L.Ld, 0, 'The ridge should obstruct the ray');
            testCase.verifyEqual(L.Ld, obj.terrain_obstruction_loss(fGHz, He, theta_0, d, h, 'slant'), 'AbsTol', 1e-12);
            % p1 = 50% is above beta at 45 deg latitude, so L_dtb = L_d (Eq (13))
            testCase.verifyEqual(L.Ldtb, L.Ld, 'AbsTol', 1e-12);

            Lk = calc('terrainMethod', 'knife-edge');
            testCase.verifyEqual(Lk.Ld, obj.terrain_obstruction_loss(fGHz, He, theta_0, d, h, 'knife-edge'), 'AbsTol', 1e-12);

            L0 = calc('Ld', 0);
            testCase.verifyEqual(L0.Ld, 0);
            testCase.verifyEqual(L.Lb - L0.Lb, L.Ldtb, 'AbsTol', 1e-9);
        end

        function p526_finite_width_screen_eq71_72(testCase)
            % Test: p526_finite_width_screen_eq71_72
            % ITU-R P.526-16 Sec 5.1: J_min by amplitude addition, Eq (71),
            % and J_av by power addition, Eq (72), over the top and two
            % side edges, each J(nu) from Eq (31) at its own nu.
            % Expected values computed independently.

            obj = testCase.ITURP619;

            [Jmin, Jav] = obj.finite_width_screen_loss(2.0, 1.0, 1.5);
            testCase.verifyEqual([Jmin, Jav], [6.788509820768912, 11.311720609340378], 'AbsTol', 1e-9);

            % Three equal edges: J(nu) - 20 log 3 and J(nu) - 10 log 3
            [Jmin, Jav] = obj.finite_width_screen_loss(1.0, 1.0, 1.0);
            J1 = obj.knife_edge_loss(1.0);
            testCase.verifyEqual([Jmin, Jav], [J1 - 20*log10(3), J1 - 10*log10(3)], 'AbsTol', 1e-12);
            testCase.verifyEqual([Jmin, Jav], [4.383303840566677, 9.1545163877633], 'AbsTol', 1e-9);

            % Ray clear of both sides: warned, and the loss is negative
            testCase.verifyWarning(@() obj.finite_width_screen_loss(2.0, -1.0, -1.0), 'P619:screenNotShadowed');
            s = warning('off', 'P619:screenNotShadowed');
            [Jmin, Jav] = obj.finite_width_screen_loss(2.0, -1.0, -1.0);
            warning(s);
            testCase.verifyEqual([Jmin, Jav], [-6.492436934000397, -3.037284708452172], 'AbsTol', 1e-9);
        end

        function tl_p619_single_given_ld(testCase)
            % Test: tl_p619_single_given_ld
            % ITU-R P.619-6 Sec 2.6: an L_d given for a specific obstruction
            % (building, finite-width screen) is used as L_dtb without the
            % terrain ducting adjustment of Eq (13) (KI-P619-6-024), and
            % needs no terrain profile. With neither, L_dtb = 0.
            % p1 = 1% is below beta = 9.89% at 45 deg latitude, where Eq (13)
            % would reduce a terrain L_d.

            obj = testCase.ITURP619;
            calc = @(d, h, varargin) obj.tl_p619_single(10, 100, true, 1, 0, 100, 90, 90, 2, 1, ...
                45, 45, 9, 9, 50, 20, d, h, varargin{:});

            [Jmin, ~] = obj.finite_width_screen_loss(2.0, 1.0, 1.5);
            L = calc([], [], 'Ld', Jmin);
            testCase.verifyEqual(L.Ld, Jmin);
            testCase.verifyEqual(L.Ldtb, Jmin, 'AbsTol', 1e-12, 'Given L_d is not reduced by Eq (13)');

            L0 = calc([], []);
            testCase.verifyEqual([L0.Ld, L0.Ldtb], [0, 0], 'No profile and no L_d: no obstruction');
            testCase.verifyEqual(L.Lb - L0.Lb, Jmin, 'AbsTol', 1e-9);
        end
    end

    methods (Access = private)
        function p835_profile_validation_helper(testCase, csvFile, profileType)
            % Helper to validate p835 profile against known values in a CSV.
            csvPath = fullfile(fileparts(mfilename('fullpath')), "testdata", csvFile);
            tbl = readtable(csvPath);
            req = ["height_km","temp_K","pressure_hPa","wvd_gm3","n"];
            testCase.verifyTrue(all(ismember(req, string(tbl.Properties.VariableNames))), ...
                "CSV missing required columns.");
            absTol = 1e-7;
            for k = 1:height(tbl)
                height_km = tbl.height_km(k);
                exp_temp_K = tbl.temp_K(k);
                exp_pressure_hPa = tbl.pressure_hPa(k);
                exp_wvd_gm3 = tbl.wvd_gm3(k);
                exp_n = tbl.n(k);
                [act_temp_K, act_pressure_hPa, act_wvd_gm3, act_n] = ...
                    testCase.ITURP619.p835_std_atm_profiles(height_km, profileType);
                testCase.verifyEqual(act_temp_K,      exp_temp_K,      "AbsTol", absTol, ...
                    sprintf("Row %d: height_km=%.6g (temp_K)", k, height_km));
                testCase.verifyEqual(act_pressure_hPa, exp_pressure_hPa, "AbsTol", absTol, ...
                    sprintf("Row %d: height_km=%.6g (pressure_hPa)",k, height_km));
                testCase.verifyEqual(act_wvd_gm3,     exp_wvd_gm3,     "AbsTol", absTol, ...
                    sprintf("Row %d: height_km=%.6g (wvd_gm3)", k, height_km));
                testCase.verifyEqual(act_n,           exp_n,           "AbsTol", absTol, ...
                    sprintf("Row %d: height_km=%.6g (n)", k, height_km));
            end
        end
    end

    methods (Static, Access = private)
        function Ag = gaseousAttenuation(obj, f, e2sflag, He, Hs, phi_e, phi_s, Dphi, atm_type)
            % gaseousAttenuation
            % Attachment C as tl_p619_single sets it up: layers of
            % Rec. ITU-R P.676 eq. (16) from He up to min(Hs, 100 km),
            % profiles at the layer mid-points. Stands in for
            % atm_gaseous_attenuation of the alastairUK implementation.
            hl = obj.p676_slant_path_geometry16(He, min(Hs, 100));
            hmid = 0.5 * (hl(1:end-1) + hl(2:end));
            [T, P, rho, n] = obj.p835_std_atm_profiles(hmid, atm_type);
            if e2sflag
                Ag = obj.atm_attenuation_E2s(f, He, Hs, phi_e, phi_s, Dphi, hl, rho, T, P, n, true, atm_type);
            else
                Ag = obj.atm_attenuation_s2E(f, He, Hs, phi_e, phi_s, Dphi, hl, rho, T, P, n, true);
            end
        end

        function p = dataFile(name)
            % dataFile
            % Build an absolute path to a CSV under ./testdata next to this file.
            % Inputs:
            %   name - string/char, CSV filename (e.g. 'my_test.csv')
            % Outputs:
            %   p - absolute path to the CSV
            testDir = fileparts(which('P619Tests'));
            p = fullfile(testDir, 'testdata', name);
        end
    end
end
