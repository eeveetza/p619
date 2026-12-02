%     Class implementing Recommendation ITU-R P.619-5
%     Recommendation ITU-R P.619 provides methods for predicting signal
%     propagation losses for interfering signals between stations in space
%     and stations on (or near to) the surface of the Earth in the overall
%     frequency range of 100 MHz to 100 GHz, except for a few exceptions
%     restricted to lower frequencies which will be specified where they
%     are described. This Recommendation provides methods to predict
%     the propagation losses not exceeded for 0.001%-50% of the time.
%     Guidance is given for single entry as well as multiple entry
%     propagation losses in analyses that determine interfering signals,
%     where correlations of temporal variability and location variability
%     may be influential.
%
%     Ionospheric scintillation from Rec. ITU-R P.531 is not implemented:
%     the software for P.531 is Fortran under a licence that restricts
%     redistribution and limits use to scientific purposes (see ITU-R
%     contribution 3M/295). In equation (14) A_s is therefore 0 below
%     10 GHz, where the Recommendation uses ionospheric scintillation;
%     the tropospheric term is not substituted.
%
%     This implementation is not yet complete and is work under progress
%
%     Rev   Date        Author                          Description
%     -------------------------------------------------------------------------------
%     v0    05JUL24     Ivica Stevanovic, OFCOM         Initial version
%     v1    14APR25     Ivica Stevanovic, OFCOM         Updated with P.835-7 standard atmospheres
%     v2    17JUN25     Ivica Stevanovic, OFCOM         Updated with Section 3.1 (Section 2.6 not yet implemented)

classdef P619

    methods

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                               Section 3.1
        %          Basic transmission loss for single-entry interference
        %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function L = tl_p619_single(obj, fGHz, dkm, e2sflag, p1, He, Hs, phi_e, phi_s, Dphi, atm_type, lat_s, lat_e, lon_s, lon_e, ...
                                    p2, Ga, d, h, varargin)
            %% tl_p619_single Computes basic transmission loss according to Rec ITU-R P.619-5
            % for single-entry interference
            %
            % Recommendation ITU-R P.619-5 §3.1
            %
            %
            % Inputs:
            % Variable    Unit     Type     Description
            % fGHz	      GHz	   float    Frequency
            % dkm         km       float    Path length
            % e2sflag     -        bool     If true:  Earth-to-space direction, 
            %                               If false: space-to-Earth direction
            % p1          %        float    percentage of time for which attenuation due to atmospheric gases is not exceeded 
            % He	      km	   float    Height of Earth station (above mean sea level)
            % Hs          km       float    Height of space-based station (above mean sea level)
            % phi_e       deg      float    Elevation angle of the main beam of the earth based station antenna
            % phi_s       deg      float    Elevation angle of the main beam of the space-based station antenna
            % Dphi        deg      float    Half-power beamwidth for
            %                               the space based station antenna if e2sflag = true, or 
            %                               the Earth based station antenna if e2sflag = false
            % atm_type    n.u.     int      Type of standard atmosphere from ITU-R P.835
            %                               1  - ITU-R P.835 mean annual global reference atmosphere
            %                               2  - ITU-R P.835 low-latitude reference atmosphere
            %                               31 - ITU-R P.835 summer mid-latitude reference atmosphere
            %                               32 - ITU-R P.835 winter mid-latitude reference atmosphere
            %                               41 - ITU-R P.835 summer high-latitude reference atmosphere
            %                               42 - ITU-R P.835 winter high-latitude reference atmosphere
            % lat_s       deg      float    Latitude of sub-satellite point (zero for geostationary satellite)
            % lat_e       deg      float    Latitude of earth-based station
            % lon_s       deg      float    Longitude of sub-satellite point 
            % lon_e       deg      float    Longitude of earth-based station
            % p2          %        float    Time percentage related to the attenuation due to scintillation effects 
            % Ga          dBi      float    Earth-based antenna gain in the direction of the path

            %
            % Name-Value Pair Arguments. Name is the argument name and Value is the
            % corresponding value. Name must appear inside quotes.
            % 'xpdMode'   -        string   'none', 'xpd', 'faraday' or 'hydro'
            %  if 'xpdMode' = 'xpd':
            % 'XPDValue'  dB       float    Cross polarization discrimination
            %  if 'xpdMode' = 'faraday'
            % 'Bav'       T        float    Earth's magnetic field, default 50 uT
            % 'NT'        1/m2     float    Total electron density (~1e16 to ~1e19)
            % if 'xpdMode' = 'hydro'
            % 'Tp'         %        float    Time percentage
            %                               (accepted values are 0.001, 0.01, 0.1, and 1)
            % 'Ap'        dB       float    Rain attenuation exceeded for
            %                               the required percentage of time Tp (co-polar attenuation)
            % 'tau'       deg      float    Tilt angle of the linearly
            %                               polarized electric field:
            %                               horizontal pol: tau = 0
            %                               vertical pol:   tau = 90
            %                               circular pol:   tau = 45
            %
            % 'theta'     deg      float    path elevation angle
            %
            % 'Ld'        dB       float    Diffraction loss L_d of a specific obstruction (Sec 2.6), e.g.
            %                               a building edge (p526_knife_edge_loss) or a finite-width
            %                               screen (p526_finite_width_screen_loss). Used as L_dtb
            %                               without the ducting adjustment of Eq (13), which is for
            %                               terrain only (KI-P619-6-024); d and h are then not needed.
            %                               Default []: L_d computed for terrain from the profile d, h
            %                               (ld_terrain), with Eq (13); L_dtb = 0 if d, h are empty
            % 'LdMethod'  -        string   Method for the computed L_d: 'slantpath' (ITU-R P.526-16
            %                               Sec 4.6, default) or 'knifeedge' (single knife edge,
            %                               Sec 4.1, nu from P.619-6 Eq (12a))
            %
            % The terrain profile d (km from the earth-based station) and h
            % (m above sea level) should run along the azimuth towards the
            % space station (Attachment A, Step 8).
            % Outputs:
            %
            % Lb          dB       float    Basic transmission loss


            %if (p_ag < 0.001 || p_ag > 99.999)
            %    error('Time percentage related to atmospheric gases must be within the range [0.001, 99.999] %.');
            %end
        if (~ismember(atm_type, [1, 2, 31, 32, 41, 42] ))
            errmsg =  sprintf(['The atm_type can take the following values:\n' ...
                '1  for ITU-R P.835 mean annual global reference atmosphere \n' ...
                '2  for ITU-R P.835 low-latitude reference atmosphere\n' ...
                '31 for ITU-R P.835 summer mid-latitude reference atmosphere\n' ...
                '32 for ITU-R P.835 winter mid-latitude reference atmosphere\n' ...
                '41 for ITU-R P.835 summer high-latitude reference atmosphere\n' ...
                '42 for ITU-R P.835 winter high-latitude reference atmosphere)']);
            error(errmsg);
        end
   

            % Parse the optional input
            iP = inputParser;
            iP.FunctionName = 'tl_p619_single';

            % Required option: xpdMode
            validXPDModes = {'none', 'xpd', 'faraday', 'hydro'};
            addParameter(iP, 'xpdMode', 'none', @(x) any(validatestring(x, validXPDModes)));

            % Parameters for different modes
            addParameter(iP, 'XPDValue', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
            addParameter(iP, 'Bav', [], @(x) isempty(x) || isnumeric(x));
            addParameter(iP, 'NT', [], @(x) isempty(x) || isnumeric(x));
            addParameter(iP, 'Tp', [], @(x) assert( isempty(x) || ( isnumeric(x) && (x == 0.001 || x == 0.01 || x == 0.1 || x == 1)) , "The model accepts the following values for Tp: 0.001, 0.01, 0.1, or 1." ) );
            addParameter(iP, 'Ap', [], @(x) isempty(x) || isnumeric(x));
            addParameter(iP, 'tau', [], @(x) assert( isempty(x) || (isnumeric(x) && (x == 0 || x == 45 || x == 90)), "tau can take take the values 0, 45 or 90." ) );
            addParameter(iP, 'theta', [], @(x) isempty(x) || isnumeric(x));
            addParameter(iP, 'Ld', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 0));
            addParameter(iP, 'LdMethod', 'slantpath', @(x) any(validatestring(x, {'slantpath', 'knifeedge'})));


            % Parse optional inputs
            parse(iP, varargin{:});
            opts = iP.Results;

            %% Free-space basic transmission loss

            Lbfs = tl_free_space(obj, fGHz, dkm);

            %% Attenuation due to depolarization

            switch lower(opts.xpdMode)
                case 'none'
                    Ax = 0;

                case 'xpd'
                    if isempty(opts.XPDValue)
                        error('XPDValue must be provided for Mode ''xpd''.');
                    end

                    [Ax, ~] = co_and_cross_polar_attenuation(obj, opts.XPDValue);

                case 'faraday'
                    if isempty(opts.Bav) || isempty(opts.NT)
                        error('Bav and NT must be provided for Mode ''faraday''.');
                    end
                    % Faraday rotation can be ignored at or above 10 GHz
                    % (Sec 2.2, 2.2.2)
                    if (fGHz >= 10)
                        Ax = 0;
                    else
                        % TODO: This functions gives back complex values when
                        % cos/sin of thetaF is negative.
                        [Ax, ~] = faraday_co_and_cross_polar_attenuation2(obj, fGHz, opts.Bav, opts.NT);
                    end

                case 'hydro'
                    if any(cellfun(@isempty, {opts.Tp, opts.Ap, opts.tau, opts.theta}))
                        error('All of Tp, Ap, tau, and theta must be provided for Mode ''hydro''.');
                    end

                    xpd = p618_hydrometeor_xpd(obj, fGHz, opts.Tp, opts.Ap, opts.tau, opts.theta);
                    if (fGHz > 4 && fGHz < 6)
                        xpd = p618_hydrometeor_xpd(obj, 6, opts.Tp, opts.Ap, opts.tau, opts.theta);
                        xpd = p618_xpd_scaling(obj, xpd, 6, opts.tau, fGHz, opts.tau);
                    end
                    Ax = hydrometeor_depolarization_attenuation(obj, xpd);

                otherwise
                    error('Unknown xpdMode.');
            end

            %% Attenuation due to atmospheric gases (Annex C)

            Ag = atm_gaseous_attenuation(obj, fGHz, e2sflag, He, Hs, phi_e, phi_s, Dphi, atm_type);

            %% Attenuation due to beamspreading (Section 2.4.2)

            % Difference in longitude between the sub-satellite point and the earth
            %                               based station, limited to less than half a circle, positive when the space
            %                               station is to the east of the earth-based station

            del_lon = lon_s - lon_e;

            % TODO: make sure it is less than half a circle and positive
            % when space station is to the east of the earth station

            % Compute free-space elevation angle
            [~, theta_0, ~] = straight_line_e2s(obj, Hs, He, lat_s, lat_e, del_lon);

            % ISSUE: Hlower is the altitude of the lower point above sea level (km) (h < 5 km).
            % It is not clear from the text of Recommendation what this
            % lower point refers to. I assumed the lower point of the path,
            % which is always the altitude of the earth station? This is
            % assumed here
            Hlower = He;
            Abs = beam_spreading_loss(obj, theta_0, Hlower);

            %% Scintillation
            % Computation of Nwet using the maps at the earth station site.
            % The scintillation intensity follows ITU-R P.618 Sec 2.4.1
            % (Attachment D, D.2), which uses the median Nwet for the
            % average year; p2 enters only through equations (49a)/(49b).
            % This also allows the full range of p2 in Attachment D, D.1
            % (0.001% to 99.999%), which the 0.1%-99% Nwet maps do not.

            % Eq (14) takes A_s from ionospheric scintillation below 10 GHz
            % and from tropospheric scintillation above. Ionospheric
            % scintillation (Sec 2.5.1, Rec. ITU-R P.531) is not
            % implemented, so A_s = 0 below 10 GHz rather than substituting
            % the tropospheric term. At exactly 10 GHz, where Eq (14) is
            % silent (KI-P619-6-012), the tropospheric term is used, as
            % Sec 2.5.1 allows ionospheric scintillation to be ignored from
            % 10 GHz.

            if (fGHz < 10)
                warning('tl_p619_single: ionospheric scintillation (Rec. ITU-R P.531) is not implemented; A_s = 0 below 10 GHz.');
                Ast = 0;
            else
                Nwet = get_interp2_Nwet_Annual_time_location(obj, 50, lon_e, lat_e);

                Ast = tropospheric_scintillation(obj, fGHz, p2, Nwet, theta_0, Ga);
            end
            
            %% Diffraction/Ducting due to obstruction (Section 2.6)

            if ~isempty(opts.Ld)

                % L_d given for a specific obstruction, e.g. a building as a
                % knife edge or a finite-width screen
                % (p526_finite_width_screen_loss). The ducting adjustment of
                % equation (13) is for terrain obstruction only, and ducting
                % enhancements do not occur when obstructed by clutter
                % (Sec 2.6, KI-P619-6-024), so L_dtb = L_d.

                Ld = opts.Ld;
                Ldtb = Ld;

            elseif (isempty(d) || isempty(h))

                % No terrain profile and no L_d: no obstruction (Sec 2.6)

                Ld = 0;
                Ldtb = 0;

            else

                % Find radio-refractivity lapse rate dN
                % using the digital maps at the Earth station site

                DN = get_interp2(obj, 'DN50',lon_e,lat_e);

                k50 = 157/(157-DN);     % (5) ITU-R P.452

                ae = 6371*k50;          % (6a) ITU-R P.452

                [d_hoz, th_hoz] = p452_path_profile(obj, d, h, He*1000, ae);

                % Diffraction loss L_d due to terrain, from the profile along
                % the ray at the apparent elevation (ITU-R P.526-16 Sec 4.6)

                Ld = ld_terrain(obj, fGHz, He, theta_0, d, h, opts.LdMethod);

                % Ducting-enhanced diffraction loss not exceeded for p1% of
                % the time, equation (13) (Ld = 0 gives Ldtb = 0)

                Ldtb = tl_dtb(obj, fGHz, p1, lat_e, th_hoz, d_hoz, Ld);

            end

            % Total basic transmission loss (Equation 14)

            Lb = Lbfs + Ax + Ag + Abs + Ast + Ldtb;
            L.Lb = Lb;
            L.Lbfs = Lbfs;
            L.Ax = Ax;
            L.Ag = Ag;
            L.Abs = Abs;
            L.Ast = Ast;
            L.Ld = Ld;
            L.Ldtb = Ldtb;
        end



        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                               Section 2.1                               %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Lbfs = tl_free_space(obj, fGHz, dkm)
            %%tl_free_space Computes basic transmission loss in free space
            %
            % Recommendation ITU-R P.619-5 §2.1
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % fGHz	      GHz	   float    Frequency
            % dkm         km       float    Path length
            %
            % Outputs:
            %
            % Lbfs        dB       float    Free space basic transmission loss


            Lbfs = 92.45 + 20*log10(fGHz*dkm);                        % (1)


        end


        function [g_0, g_w] = p676d11_ga(obj, f, p, rho, T)
            %p676d11_ga Specific attenuation due to dry air and water vapour
            % [g_0, g_w] = p676d11_ga(f, p, rho, T)
            % This function computes the specific attenuation due to dry air and water vapour,
            % at frequencies up to 1 000 GHz for different values of of pressure, temperature
            % and humidity by means of a summation of the individual resonance lines from
            % oxygen and water vapour according to ITU-R P.676-11
            %
            % Input parameters:
            % f       -   Frequency (GHz)
            % p       -   Dry air pressure (hPa)
            % rho     -   Water vapor density (g/m^3)
            % T       -   Temperature (K)
            %
            % Output parameters:
            % g_o, g_w   -   specific attenuation due to dry air and water vapour


            %% spectroscopic data for oxygen
            %             f0        a1    a2     a3   a4     a5     a6
            oxygen = [50.474214, 0.975, 9.651, 6.690, 0.0, 2.566, 6.850;
                50.987745, 2.529, 8.653, 7.170, 0.0, 2.246, 6.800;
                51.503360, 6.193, 7.709, 7.640, 0.0, 1.947, 6.729;
                52.021429, 14.320, 6.819, 8.110, 0.0, 1.667, 6.640;
                52.542418, 31.240, 5.983, 8.580, 0.0, 1.388, 6.526;
                53.066934, 64.290, 5.201, 9.060, 0.0, 1.349, 6.206;
                53.595775, 124.600, 4.474, 9.550, 0.0, 2.227, 5.085;
                54.130025, 227.300, 3.800, 9.960, 0.0, 3.170, 3.750;
                54.671180, 389.700, 3.182, 10.370, 0.0, 3.558, 2.654;
                55.221384, 627.100, 2.618, 10.890, 0.0, 2.560, 2.952;
                55.783815, 945.300, 2.109, 11.340, 0.0, -1.172, 6.135;
                56.264774, 543.400, 0.014, 17.030, 0.0, 3.525, -0.978;
                56.363399, 1331.800, 1.654, 11.890, 0.0, -2.378, 6.547;
                56.968211, 1746.600, 1.255, 12.230, 0.0, -3.545, 6.451;
                57.612486, 2120.100, 0.910, 12.620, 0.0, -5.416, 6.056;
                58.323877, 2363.700, 0.621, 12.950, 0.0, -1.932, 0.436;
                58.446588, 1442.100, 0.083, 14.910, 0.0, 6.768, -1.273;
                59.164204, 2379.900, 0.387, 13.530, 0.0, -6.561, 2.309;
                59.590983, 2090.700, 0.207, 14.080, 0.0, 6.957, -0.776;
                60.306056, 2103.400, 0.207, 14.150, 0.0, -6.395, 0.699;
                60.434778, 2438.000, 0.386, 13.390, 0.0, 6.342, -2.825;
                61.150562, 2479.500, 0.621, 12.920, 0.0, 1.014, -0.584;
                61.800158, 2275.900, 0.910, 12.630, 0.0, 5.014, -6.619;
                62.411220, 1915.400, 1.255, 12.170, 0.0, 3.029, -6.759;
                62.486253, 1503.000, 0.083, 15.130, 0.0, -4.499, 0.844;
                62.997984, 1490.200, 1.654, 11.740, 0.0, 1.856, -6.675;
                63.568526, 1078.000, 2.108, 11.340, 0.0, 0.658, -6.139;
                64.127775, 728.700, 2.617, 10.880, 0.0, -3.036, -2.895;
                64.678910, 461.300, 3.181, 10.380, 0.0, -3.968, -2.590;
                65.224078, 274.000, 3.800, 9.960, 0.0, -3.528, -3.680;
                65.764779, 153.000, 4.473, 9.550, 0.0, -2.548, -5.002;
                66.302096, 80.400, 5.200, 9.060, 0.0, -1.660, -6.091;
                66.836834, 39.800, 5.982, 8.580, 0.0, -1.680, -6.393;
                67.369601, 18.560, 6.818, 8.110, 0.0, -1.956, -6.475;
                67.900868, 8.172, 7.708, 7.640, 0.0, -2.216, -6.545;
                68.431006, 3.397, 8.652, 7.170, 0.0, -2.492, -6.600;
                68.960312, 1.334, 9.650, 6.690, 0.0, -2.773, -6.650;
                118.750334, 940.300, 0.010, 16.640, 0.0, -0.439, 0.079;
                368.498246, 67.400, 0.048, 16.400, 0.0, 0.000, 0.000;
                424.763020, 637.700, 0.044, 16.400, 0.0, 0.000, 0.000;
                487.249273, 237.400, 0.049, 16.000, 0.0, 0.000, 0.000;
                715.392902, 98.100, 0.145, 16.000, 0.0, 0.000, 0.000;
                773.839490, 572.300, 0.141, 16.200, 0.0, 0.000, 0.000;
                834.145546, 183.100, 0.145, 14.700, 0.0, 0.000, 0.000];

            %% spectroscopic data for water-vapor %Table 2, modified in version P.676-11
            %            f0       b1    b2    b3   b4   b5   b6
            vapor = [22.235080 .1079 2.144 26.38 .76 5.087 1.00;
                67.803960 .0011 8.732 28.58 .69 4.930 .82;
                119.995940 .0007 8.353 29.48 .70 4.780 .79;
                183.310087 2.273 .668 29.06 .77 5.022 .85;
                321.225630 .0470 6.179 24.04 .67 4.398 .54;
                325.152888 1.514 1.541 28.23 .64 4.893 .74;
                336.227764 .0010 9.825 26.93 .69 4.740 .61;
                380.197353 11.67 1.048 28.11 .54 5.063 .89;
                390.134508 .0045 7.347 21.52 .63 4.810 .55;
                437.346667 .0632 5.048 18.45 .60 4.230 .48;
                439.150807 .9098 3.595 20.07 .63 4.483 .52;
                443.018343 .1920 5.048 15.55 .60 5.083 .50;
                448.001085 10.41 1.405 25.64 .66 5.028 .67;
                470.888999 .3254 3.597 21.34 .66 4.506 .65;
                474.689092 1.260 2.379 23.20 .65 4.804 .64;
                488.490108 .2529 2.852 25.86 .69 5.201 .72;
                503.568532 .0372 6.731 16.12 .61 3.980 .43;
                504.482692 .0124 6.731 16.12 .61 4.010 .45;
                547.676440 .9785 .158 26.00 .70 4.500 1.00;
                552.020960 .1840 .158 26.00 .70 4.500 1.00;
                556.935985 497.0 .159 30.86 .69 4.552 1.00;
                620.700807 5.015 2.391 24.38 .71 4.856 .68;
                645.766085 .0067 8.633 18.00 .60 4.000 .50;
                658.005280 .2732 7.816 32.10 .69 4.140 1.00;
                752.033113 243.4 .396 30.86 .68 4.352 .84;
                841.051732 .0134 8.177 15.90 .33 5.760 .45;
                859.965698 .1325 8.055 30.60 .68 4.090 .84;
                899.303175 .0547 7.914 29.85 .68 4.530 .90;
                902.611085 .0386 8.429 28.65 .70 5.100 .95;
                906.205957 .1836 5.110 24.08 .70 4.700 .53;
                916.171582 8.400 1.441 26.73 .70 5.150 .78;
                923.112692 .0079 10.293 29.00 .70 5.000 .80;
                970.315022 9.009 1.919 25.50 .64 4.940 .67;
                987.926764 134.6 .257 29.85 .68 4.550 .90;
                1780.000000 17506. .952 196.3 2.00 24.15 5.00];

            a1 = oxygen(:,2);
            a2 = oxygen(:,3);
            a3 = oxygen(:,4);
            a4 = oxygen(:,5);
            a5 = oxygen(:,6);
            a6 = oxygen(:,7);

            b1 = vapor(:,2);
            b2 = vapor(:,3);
            b3 = vapor(:,4);
            b4 = vapor(:,5);
            b5 = vapor(:,6);
            b6 = vapor(:,7);



            theta = 300.0/T;

            e = rho * T / 216.7;        % equation (4)

            %% Oxygen computation
            fi = oxygen(:,1);

            Si = a1 .* 1e-7 * p * theta.^3 .*exp(a2 * (1.0 - theta));       % equation (3)

            df = a3 .* 1e-4 .* (p .* theta .^ (0.8-a4) + 1.1 * e * theta);  % equation (6a)

            % Doppler broadening

            df = sqrt( df.*df + 2.25e-6);                                   % equation (6b)

            delta = (a5 + a6 * theta) * 1e-4 * (p + e) .* theta.^(0.8);     % equation (7)

            Fi = f ./ fi .* (  (df - delta .* (fi - f))./( (fi - f).^2 + df.^2  ) + ...
                (df - delta .* (fi + f))./( (fi + f).^2 + df.^2  ));        % equation (5)

            d = 5.6e-4 * (p + e) * theta.^(0.8);                            % equation (9)

            Ndf = f * p * theta.^2 *( 6.14e-5/(d * (1 + (f/d).^2) ) + ...
                1.4e-12 * p * theta.^(1.5)/(1 + 1.9e-5 * f.^(1.5)) );       % equation (8)

            % specific attenuation due to dry air (oxygen, pressure induced nitrogen
            % and non-resonant Debye attenuation), equations (1-2)

            g_0 = 0.182 * f * (sum(Si .* Fi) + Ndf);


            %% vapor computation

            fi = vapor(:,1);

            Si = b1 .* 1e-1 .* e .* theta.^3.5 .*exp(b2 .* (1.0 - theta));      % equation (3)

            df = b3 .* 1e-4 .* (p .* theta .^ (b4) + b5 .* e .* theta.^b6);     % equation (6a)

            % Doppler broadening

            df = 0.535 .* df + sqrt( 0.217* df.*df + 2.1316e-12 * fi.*fi/theta); % equation (6b)

            delta = 0;                                                           % equation (7)

            Fi = f ./ fi .* (  (df - delta .* (fi - f))./( (fi - f).^2 + df.^2  ) + ...
                (df - delta.* (fi + f))./( (fi + f).^2 + df.^2  ));              % equation (5)

            % specific attenuation due to water vapour, equations (1-2)

            g_w = 0.182 * f * (sum(Si .* Fi) );

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                               Section 2.2.1                             %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function [Ax, Ac] = co_and_cross_polar_attenuation(obj, xpd)
            %%co_and_cross_polar_attenuation Computes co- and cross-polar
            % attenutations
            %
            % Recommendation ITU-R P.619-5 §2.2.1
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % xpd	      dB	   float    Cross-polar discrimination
            %
            % Outputs:
            %
            % Ax, Ac      dB       float    Cross- and co-polar attenuation


            Ax = 10*log10(1 + 10.^( 0.1*xpd));                        % (2a)
            Ac = 10*log10(1 + 10.^(-0.1*xpd));                        % (2a)


        end


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                               Section 2.2.2                             %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function [Ax, Ac] = faraday_co_and_cross_polar_attenuation(obj, f, Bav, NT)
            %%faraday_co_and_cross_polar_attenuation Computes co- and cross-polar
            % attenutations due to Faraday rotation,
            % can be neglected for frequencies at and above 10 GHz
            %
            % Recommendation ITU-R P.619-5 §2.2.2
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % f	          GHz	   float    Frequency
            % Bav         T        float    Earth's magnetic field, default 50 uT
            % NT          1/m2     float    Total electron density (~1e16 to ~1e19)
            %
            % Outputs:
            %
            % Ax, Ac      dB       float    Cross- and co-polar attenuation

            thetaF = 2.36e-14 * Bav * NT ./ (f.^2);    % rad          % (4)
            % TODO: cos(thetaF) and sin(thetaF) can be negative. In that
            % case Ax and Ac are not defined. This is a problem
            % The printed labels of (3a) and (3b) are swapped
            % (KI-P619-6-003): the cross-polar attenuation uses sin and the
            % co-polar attenuation uses cos, consistent with XPD = -20 log tan
            % and equations (2a), (2b) in faraday_co_and_cross_polar_attenuation2
            Ax = -20*log10(sin(thetaF));                              % (3b) as corrected
            Ac = -20*log10(cos(thetaF));                              % (3a) as corrected

        end

        function [Ax, Ac] = faraday_co_and_cross_polar_attenuation2(obj, f, Bav, NT)
            %%faraday_co_and_cross_polar_attenuation Computes co- and cross-polar
            % attenutations due to Faraday rotation,
            % can be neglected for frequencies at and above 10 GHz
            %
            % Recommendation ITU-R P.531-15 §4.2
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % f	          GHz	   float    Frequency
            % Bav         T        float    Earth's magnetic field, default 50 uT
            % NT          1/m2     float    Total electron density (~1e16 to ~1e19)
            %
            % Outputs:
            %
            % Ax, Ac      dB       float    Cross- and co-polar attenuation

            thetaF = 2.36e-14 * Bav * NT ./ (f.^2);    % rad           % (2)
            xpd = -20 * log10(tan(thetaF));                            % (3)
            [Ax, Ac] = co_and_cross_polar_attenuation(obj, xpd);

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                               Section 2.2.3                             %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function xpd = p618_hydrometeor_xpd(obj, f, p, Ap, tau, theta)
            %%p618_hydrometeor_xpd Computes the cross-polarization discrimination
            % from rain statistics. The procedure is valid for frequencies in the
            % range 6 to 55 GHz and path elevation angles below 60 degrees
            %
            % Recommendation ITU-R P.618-12 §4.1
            %
            % Inputs
            % Variable    Unit     Type     Description
            % f	          GHz	   float    Frequency
            % p           %        float    Time percentage
            %                               (accepted values are 0.001, 0.01, 0.1, and 1)
            % Ap          dB       float    Rain attenuation exceeded for
            %                               the required percentage of time p (co-polar attenuation)
            % tau         deg      float    Tilt angle of the linearly
            %                               polarized electric field vector with respect to the
            %                               horizontal 0-90 degs (for circular polarization use tau = 45)
            % theta       deg      float    path elevation angle
            %
            % Outputs:
            %
            % xpd         dB       float    Cross-polarization discrimination

            % Step 1, equation (68)

            if (theta > 60)
                error('The model is valid for path elevation angles up to 60 deg.');
            end

            if (f >= 6 && f < 9)
                Cf = 60*log10(f) - 28.3;
            elseif (f >= 9 && f < 36)
                Cf = 26*log10(f) + 4.1;
            elseif (f >= 36 && f <= 55)
                Cf = 35.9*log10(f) - 11.3;
            else
                error('The model is valid for frequencies in the range 6 - 55 GHz.');
            end

            % Step 2, equation (69)

            if (f >= 6 && f < 9)
                Vf = 30.8.*f.^(-0.21);
            elseif (f >= 9 && f < 20)
                Vf = 12.8.*f.^(0.19);
            elseif (f >= 20 && f < 40)
                Vf = 22.6;
            elseif (f >= 40 && f <= 55)
                Vf = 13.0.*f.^(0.15);
            else
                error('The model is valid for frequencies in the range 6 - 55 GHz.');
            end
            if (Ap <= 0)
                error('Rain attenuation needs to be a positive number.');
            end
            CA = Vf * log10(Ap);

            % Step 3, equation (70)

            Ctau = -10*log10(1-0.484*(1+cosd(4*tau)));

            % Step 4, equation (71)

            Ctheta = -40*log10(cosd(theta));

            % Step 5, equation (72)
            % This equation gives the values only at discrete time
            % percentages of 0.001%, 0.01%, 0.1% and 1%
            % consensus is to do it like this (for now!)

            if (p >= 1.0)
                sigma = 0.0;
            elseif (p >= 0.1)
                sigma = 5.0;
            elseif (p >= 0.01)
                sigma = 10.0;
            else 
                sigma = 15.0;
            end

            Csigma = 0.0053*sigma.^2;

            % Step 6, equation (73)
            xpd_rain = Cf - CA + Ctau + Ctheta + Csigma;

            % Step 7, equation (74)

            Cice = xpd_rain * (0.3 + 0.1 * log10(p))/2.0;

            % Step 8, equation (75)
            xpd = xpd_rain - Cice;

        end


        function xpd2 = p618_xpd_scaling(obj, xpd1, f1, tau1, f2, tau2)
            %%p618_xpd_scaling Computes long term statistics xpd2 for frequency f2
            % and polarization tilt angle tau2, when xpd1 computed at
            % the frequency f1 and polarization tilt angle tau1 is known.
            % The procedure is valid for frequencies in the range 4 to 30 GHz
            %
            % Recommendation ITU-R P.618-12 §4.3
            %
            % Inputs
            % Variable    Unit     Type     Description
            % xpd1        dB	   float    Cross-polarization discrimination
            % f1          GHz      float    Frequency (4-30 GHz)
            % tau1        deg      float    Tilt angle of the linearly
            %                               polarized electric field vector with respect to the
            %                               horizontal 0-90 degs (for circular polarizaion use tau = 45)
            % f2          GHz      float    Frequency (4-30 GHz)
            % tau2        deg      float    Tilt angle of the linearly
            %                               polarized electric field vector with respect to the
            %                               horizontal 0-90 degs (for circular polarizaion use tau = 45)

            % Outputs:
            %
            % xpd2        dB       float    Cross-polarization
            %                               discrimination at frequency f2 and polarization tilt tau2

            xpd2 = xpd1 - 20*log10( (f2 * sqrt(1-0.484*(1+cosd(4*tau2))) ) / (f1 * sqrt(1-0.484*(1+cosd(4*tau1))) ) );  % (76)

        end

        function Axq = hydrometeor_depolarization_attenuation(obj, xpd)
            %%hydrometeor_depolarization_attenuation Computes the propagation loss factor due to hydrometeor depolarization
            %
            % Recommendation ITU-R P.619-5 §2.2.3
            %
            % Inputs
            % Variable    Unit     Type     Description
            % xpd         dB       float    Cross polarization discrimination from p618_hydrometeor_xpd
            %
            % Outputs:
            %
            % Axq         dB       float    Propagation loss factor due to
            %                               hydrometeor depolarization

            % equation (6)
            Axq = -20*log10( cos( atan (10.^(-xpd/20)) ) );

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %               Section 2.4.2: Loss due to beam spreading                 %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Abs = beam_spreading_loss(obj, theta, h)
            %% beam_spreading_loss Calculates the beam spreading loss for propagation through the atmosphere
            % This effect is insignificant for elevation angles above 5 degrees
            % and it is independent of frequency over the range 1-100 GHz
            % Recommendation ITU-R P.619-5 §2.4.2
            %
            % Inputs
            % Variable    Unit     Type     Description
            % theta       deg      float    Free-space elevation angle  (theta < 10 deg)
            % h           km       float    Altitude of the lower point above sea level (km) (h <= 5 km)
            %
            % Outputs:
            %
            % Abs         dB       float    Signal loss due to beam spreading

            den =         1.728  + 0.5411 .*theta  + 0.03723.*theta.^2  + ...
                h    * (0.1815 + 0.06272.*theta  + 0.0138 .*theta.^2) + ...
                h.^2 .* (0.01727 + 0.008288.*theta);

            nom = 0.5411 + 0.07446.*theta + h .* (0.06272 + 0.0276.*theta) + h.^2 * 0.008288;

            B = 1 - nom./den.^2;

            % ISSUE: Equation (10) has a \pm sign in front. The results in Figure
            % 8 are always positive. It would be reasonable to assume that Abs should always
            % be positive and instead of \pm one should use absolute value?
            % This assumption is adopted here

            Abs = abs( 10*log10(B) );

        end

        function Abs = beam_spreading_loss_834_9(obj, theta0, h)
            % beam_spreading_los_834_9 Beam spreading term using fixed sign (no +/-).
            %
            % Spec:
            %   Newer text: Abs = -10*log10(B) with B defined by Eq (16).
            %
            % Inputs:
            %   theta0 (deg) : elevation angle of line connecting Tx/Rx points (can be < 0 if below horizon)
            %   h      (km)  : altitude of the lower point above sea level
            %
            % Output:
            %   Abs (dB)     : beam spreading term (can be negative if B > 1)

            den = 1.728  + 0.5411 .*theta0  + 0.03723.*theta0.^2  + ...
                h * (0.1815 + 0.06272.*theta0  + 0.0138 .*theta0.^2) + ...
                h.^2 .* (0.01727 + 0.008288.*theta0);

            nom = 0.5411 + 0.07446.*theta0 + h .* (0.06272 + 0.0276.*theta0) + h.^2 * 0.008288;

            B = 1 - nom./den.^2;

            if any(B <= 0)
                error('beam_spreading_los_834_9:InvalidB', 'B must be > 0 to compute log10(B).');
            end

            Abs = -10*log10(B);
        end


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %               Section 2.5.1: Ionospheric scintillation                  %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        % ISSUE: not implemented, Recommendation ITU-R P.531 integral software in
        % Fortran that cannot be distributed and has scientific only use in
        % the license conditions.
        % Ionospheric scintillation can be ignored above 10 GHz

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Section 2.6: Diffraction/ducting loss due to specific obstruction      %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Ldtb = tl_dtb(obj, fGHz, p, phi, th_hoz, d_hoz, Ld )
            %%tl_dbt Computes diffraction/ducting loss due to specific
            %%obstruction
            %
            % Recommendation ITU-R P.619-5  Section 2.6
            %

            % Inputs
            % Variable    Unit     Type     Description
            % fGHz        GHz      float    Frequency
            % p           %        float    Time percentage for which the loss is not exceeded
            % phi         deg      float    Latitude of the site
            % th_hoz      mrad     float    Elevation angle of the Earth-based station's horizon above horizontal (P.452-18, (137) )
            % d_hoz       km       float    Horizon distance of the Earth-based station (P.452-18, (141) )
            % Ld          dB       float    Diffraction loss due to a local obstruction computed using models from ITU-R P.526.
            %                               Ld = 0, if no obstacle enters the first Fresnel zone of a radio ray
            %                               Ld = J(nu) Section 4.1 of Rec P.526 for a single knife-edge obstacle
            %                               Ld = Jmin(nu) Section 5.1 of Rec P.526 for a finite-width screen
            %                               Section 4.6 of Rec P.526 for a general slant path terrain obstruction
            % Outputs:
            %
            % Ldbt        dB       float    Diffraction/Ducting loss due to specific obstruction
            

            thetas = th_hoz - 0.1*d_hoz;  % mrad (13e)

            Ads = 0;

            if (thetas > 0)

                Ads = 20*log10( 1 + 0.361 * thetas * sqrt(fGHz * d_hoz) ) + 0.264*thetas*fGHz.^(1.0/3.0);    % (13d)

            end

            beta = 4.17;

            if (abs(phi) <= 70)
                beta = 10.^(-0.015 * abs(phi) + 1.67);  % % (13c)
            end

            dn = 600 / (1+ fGHz);   % km 

            Gamma = 1.076/( (2.0058-log10(beta)).^1.012 ) * exp( -(9.51 -4.8*log10(beta) + 0.198*(log10(beta)).^2)*1e-6*dn^1.13 );  %(13b)

            Ap = 0;

            if (p < beta)

                Ap = (1.2 + 3.7e-3 * dn) * log10(p/beta) + 12* ((p/beta).^Gamma - 1);    % dB   (13a)
            end


            Ldtb = Ld;

            if (p < beta)
                
                Ldtb = max (Ld + min(Ap + Ads, 0), 0);   % dB (13)
                
            end

            return 
        end



        function [d_hoz, th_hoz] = p452_path_profile(obj, d, h, hts, ae)
            %% p452_path_profile Computes th_hoz and d_hoz according to equations (137) and (141) of Rec ITU-R P.452-18
            %
            % Input parameters:
            % d         -   vector of terrain profile distances from the Earth station [0,dtot] (km)
            % h         -   vector of terrain profile heights amsl (m)
            % hts       -   Earth station height elevation amsl (m)
            % ae        -   median effective Earth's radius (c.f. Eq (6a)Dear )
            %
            % Output parameters:
            %
            % d_hoz        -   Earth station antenna horizon distance (km)
            % th_hoz       -   Earth station antenna horizon elevation angle (mrad)
            
            n = length(d);
        
            % Earth station antenna horizon elevation angle and distance

            ii = 2:n-1;

            theta = 1000 * atan( (h(ii) - hts)./(1000 * d(ii) ) - d(ii)./(2*ae) );  % Eq (138)

            theta_max = max(theta);                        % Eq (137)


            kindex = find(theta == theta_max);

            lt = kindex(1)+1;

            dlt = d(lt);                             % Eq (141)

            d_hoz = dlt;
            th_hoz = theta_max;

            return
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %        Recommendation ITU-R P.526-16: diffraction loss L_d             %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function J = p526_knife_edge_loss(obj, nu)
            %% p526_knife_edge_loss Single knife-edge diffraction loss J(nu)
            %
            % Recommendation ITU-R P.526-16, Sec 4.1, Eq (31)
            %
            % Eq (31) is given for nu > -0.78 only. Below that the loss is
            % taken as zero, as Sec 4.5.1 and Sec 4.6.1 do (KI-P526-16-033).
            %
            % Inputs
            % Variable    Unit     Type     Description
            % nu          -        float    Diffraction parameter (scalar or array), Eq (26)-(29)
            %
            % Outputs:
            % J           dB       float    Knife-edge diffraction loss, same size as nu

            J = zeros(size(nu));

            k = nu > -0.78;

            J(k) = 6.9 + 20*log10( sqrt((nu(k) - 0.1).^2 + 1) + nu(k) - 0.1 );   % (31)
        end

        function [Jmin, Jav] = p526_finite_width_screen_loss(obj, nu_top, nu_left, nu_right)
            %% p526_finite_width_screen_loss Diffraction loss behind a finite-width screen
            %
            % Recommendation ITU-R P.526-16, Sec 5.1, Eq (71), (72)
            % (used by ITU-R P.619-6 Sec 2.6 for L_d of a finite-width screen)
            %
            % The screen is three knife edges: its top and its two sides.
            % Each edge's loss J(nu) is from Eq (31) at that edge's own nu
            % (KI-P526-16-021), taken as zero for nu <= -0.78 as in
            % p526_knife_edge_loss (KI-P526-16-033). J_min (Eq (71), amplitude
            % addition) and J_av (Eq (72), power addition) are alternative
            % estimates of the minimum and average loss.
            %
            % The model is for a receiver in the shadow of the screen. An
            % edge with nu <= -0.78 means the ray passes clear of that edge,
            % its j is 1, and J_min or J_av can come out negative; a warning
            % is given.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % nu_top      -        float    Diffraction parameter of the top edge, e.g. P.619-6 Eq (12a)
            % nu_left     -        float    Diffraction parameter of the left edge
            % nu_right    -        float    Diffraction parameter of the right edge
            %
            % Outputs:
            % Jmin        dB       float    Minimum diffraction loss, Eq (71)
            % Jav         dB       float    Average diffraction loss, Eq (72)

            nu = [nu_top, nu_left, nu_right];

            if any(nu <= -0.78)
                warning('P619:screenNotShadowed', 'p526_finite_width_screen_loss: an edge has nu <= -0.78, so the ray is not in the shadow of the whole screen; J_min and J_av may be negative.');
            end

            j = 10.^(p526_knife_edge_loss(obj, nu) / 20);             % Step 2

            Jmin = -20 * log10( sum(1 ./ j) );                        % (71)
            Jav  = -10 * log10( sum(1 ./ j.^2) );                     % (72)
        end

        function [nu, J] = p526_slant_path_bullington(obj, x, y, lambda)
            %% p526_slant_path_bullington Bullington knife-edge loss for an Earth-space slant path
            %
            % Recommendation ITU-R P.526-16, Sec 4.6.1, Eq (26), (31), Fig. 15
            %
            % The terrain is given in a frame aligned with the direct ray
            % from the earth-based antenna towards the space station, which
            % is at great distance, so rays to it are parallel and the d2
            % term of Eq (26) is omitted.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % x           m        float    Distance of each terrain point along the direct ray (> 0)
            % y           m        float    Height of each terrain point perpendicular to the direct ray
            %                               (positive above the ray)
            % lambda      m        float    Wavelength
            %
            % Outputs:
            % nu          -        float    Diffraction parameter (-Inf if there is no terrain)
            % J           dB       float    Bullington knife-edge loss, Eq (31), 0 for nu <= -0.78

            if isempty(x)
                nu = -Inf;
                J = 0;
                return
            end

            h = max(y);

            if (h > 0)
                % Not line-of-sight: h is the perpendicular distance between
                % the direct ray and the parallel ray tangent to the
                % terrain; d1 runs along the direct ray to the foot of the
                % apex where that ray meets the steepest ray from the
                % antenna (angle alpha1), Fig. 15

                alpha1 = max(atan2(y, x));
                d1 = h / tan(alpha1);
                nu = h * sqrt(2 / (lambda * d1));                     % (26), d2 omitted
            else
                % Line-of-sight: h is negative, taken where the Fresnel
                % clearance is smallest, i.e. where nu is largest
                nu = max(y .* sqrt(2 ./ (lambda * x)));               % (26), d2 omitted
            end

            J = p526_knife_edge_loss(obj, nu);                        % (31)
        end

        function Le = p526_slant_path_plane_earth(obj, x, y, lambda)
            %% p526_slant_path_plane_earth Effective plane-Earth loss for an Earth-space slant path
            %
            % Recommendation ITU-R P.526-16, Sec 4.6.2, Eq (68), Fig. 16
            %
            % Terrain points are raised perpendicular to the direct ray by
            % R = sqrt(lambda*d1/pi), i.e. 1/sqrt(pi) of the first Fresnel
            % radius (KI-P526-16-016), before the tangent rays are found.
            % With the space station at great distance, Eq (68) is used with
            % h the height of the obstruction triangle.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % x           m        float    Distance of each terrain point along the direct ray (> 0)
            % y           m        float    Height of each terrain point perpendicular to the direct ray
            % lambda      m        float    Wavelength
            %
            % Outputs:
            % Le          dB       float    Effective plane-Earth obstruction loss relative to free space
            %                               (0 if the raised terrain does not reach the direct ray)

            Le = 0;

            if isempty(x)
                return
            end

            yr = y + sqrt(lambda * x / pi);      % raised terrain

            h = max(yr);

            if (h <= 0)
                return
            end

            alpha1 = max(atan2(yr, x));

            q = pi * alpha1 * h / lambda;

            % -40 log10( sqrt(q+1) - sqrt(q) ), written without the
            % subtraction so large q keeps its precision
            Le = 40 * log10( sqrt(q + 1) + sqrt(q) );                 % (68)
        end

        function [Leb, J, Le, nu] = p526_slant_path_diffraction(obj, fGHz, x, y)
            %% p526_slant_path_diffraction Diffraction loss for a general Earth-space slant path
            %
            % Recommendation ITU-R P.526-16, Sec 4.6.3, Eq (69), (70)
            %
            % Blends the Bullington knife-edge loss (Sec 4.6.1) with the
            % effective plane-Earth loss (Sec 4.6.2). If nu <= -0.78 the
            % diffraction loss is zero (Sec 4.6.1).
            %
            % Eq (70) has no upper limit, so k_b would exceed 1 for
            % Le > 96 dB (KI-P526-16-018); k_b is capped at 1 here, which
            % does not arise within the 50 dB range the Rec states.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % fGHz        GHz      float    Frequency
            % x           m        float    Distance of each terrain point along the direct ray (> 0)
            % y           m        float    Height of each terrain point perpendicular to the direct ray
            %
            % Outputs:
            % Leb         dB       float    Blended slant-path diffraction loss, Eq (69)
            % J           dB       float    Bullington knife-edge loss, Sec 4.6.1
            % Le          dB       float    Effective plane-Earth loss, Sec 4.6.2
            % nu          -        float    Diffraction parameter of the Bullington construction

            lambda = 0.299792458 / fGHz;     % m

            [nu, J] = p526_slant_path_bullington(obj, x, y, lambda);

            Le = 0;
            Leb = 0;

            if (nu <= -0.78)
                return
            end

            Le = p526_slant_path_plane_earth(obj, x, y, lambda);

            kb = min(max((Le - 26) / 70, 0), 1);                      % (70)

            Leb = kb * J + (1 - kb) * Le;                             % (69)
        end

        function [x, y] = slant_path_terrain_profile(obj, Ht, theta, d, h)
            %% slant_path_terrain_profile Terrain relative to the ray towards the space station
            %
            % Recommendation ITU-R P.619-6, Sec 2.6 and Attachment E
            %
            % Traces the ray from the earth-based station at the apparent
            % elevation theta (Attachment E, Eq (51)-(58); Eq (59) above 5
            % degrees, where refraction is ignored) and expresses each
            % terrain point relative to it: y is its height perpendicular to
            % the ray and x its distance along the ray. This gives the
            % "direct ray" frame used by ITU-R P.526-16 Sec 4.6. Measuring
            % terrain relative to the refracted ray, rather than a straight
            % line, is how this implementation joins the two Recs.
            %
            % For theta <= 5 deg, y = (h - Hr) cos(theta) and
            % x = d / cos(theta) + y tan(theta), with Hr the traced ray
            % height interpolated at d; points beyond the end of the trace
            % (ray above 10 km) cannot obstruct and are dropped. For
            % theta > 5 deg the straight ray is rotated exactly, which also
            % covers 90 deg. Only points with x > 0 are returned; the first
            % profile point (the earth-based station itself) is not used.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % Ht          km       float    Altitude of the earth-based station antenna (above sea level)
            % theta       deg      float    Apparent elevation angle of the path at the earth-based station
            % d           km       float    Terrain profile distances from the earth-based station, along
            %                               the azimuth towards the space station (Attachment A, Step 8)
            % h           m        float    Terrain profile heights above sea level
            %
            % Outputs:
            % x           m        float    Distance of each terrain point along the ray
            % y           m        float    Height of each terrain point perpendicular to the ray

            Re = 6371;

            d = d(:).';
            h = h(:).' / 1000;       % km

            k = d > 0;
            d = d(k);
            h = h(k);

            if (theta <= 5)

                [Dc, Hr] = beam_clearance(obj, Ht, theta);

                k = d <= Dc(end);
                d = d(k);
                h = h(k);

                Hr_d = interp1(Dc, Hr, d, 'linear');

                y = (h - Hr_d) * cosd(theta);                    % km
                x = d / cosd(theta) + y * tand(theta);           % km

            else

                % Straight ray, Eq (59): height of terrain above the plane
                % tangent at the station, then rotated by theta
                dz = h - Ht - d.^2 / (2*Re);                     % km

                y = dz * cosd(theta) - d * sind(theta);          % km
                x = d * cosd(theta) + dz * sind(theta);          % km

            end

            x = 1000 * x;
            y = 1000 * y;

            k = x > 0;
            x = x(k);
            y = y(k);
        end

        function [Ld, J, Le] = ld_terrain(obj, fGHz, He, theta_0, d, h, method)
            %% ld_terrain Diffraction loss L_d due to terrain on an Earth-space path
            %
            % Recommendation ITU-R P.619-6, Sec 2.6, with ITU-R P.526-16
            %
            % The free-space elevation theta_0 (Attachment A) is converted
            % to the apparent elevation with equation (25) of Attachment B
            % for theta_0 <= 10 deg (outside -1 to 10 deg it warns); above
            % 10 deg refraction is negligible and theta_0 is used. The
            % terrain is taken relative to the traced ray and L_d is found by:
            %   'slantpath'  - P.526-16 Sec 4.6, Eq (69) (default), with the
            %                  terrain in the direct-ray frame
            %                  (slant_path_terrain_profile)
            %   'knifeedge'  - single knife edge, P.619-6 Sec 2.6: J(nu) of
            %                  P.526-16 Sec 4.1, Eq (31), with nu from Eq (12a).
            %                  h is the height of the obstacle above the ray
            %                  measured vertically (Fig. 9) and d1 its
            %                  horizontal distance from the earth-based
            %                  station. The obstacle is the profile point with
            %                  the largest nu.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % fGHz        GHz      float    Frequency
            % He          km       float    Altitude of the earth-based station antenna (above sea level)
            % theta_0     deg      float    Free-space elevation angle of the path
            % d           km       float    Terrain profile distances from the earth-based station
            % h           m        float    Terrain profile heights above sea level
            % method      -        string   'slantpath' (default) or 'knifeedge'
            %
            % Outputs:
            % Ld          dB       float    Diffraction loss due to terrain
            % J           dB       float    Knife-edge loss: Bullington, Sec 4.6.1 ('slantpath');
            %                               single knife edge, Sec 4.1 ('knifeedge')
            % Le          dB       float    Effective plane-Earth loss, Sec 4.6.2 (0 for 'knifeedge')

            if (nargin < 7 || isempty(method))
                method = 'slantpath';
            end

            if (theta_0 <= 10)
                theta = fs2apparent(obj, theta_0, He);           % (25)
            else
                theta = theta_0;
            end

            switch lower(method)
                case 'slantpath'
                    [x, y] = slant_path_terrain_profile(obj, He, theta, d, h);
                    [Ld, J, Le] = p526_slant_path_diffraction(obj, fGHz, x, y);
                case 'knifeedge'
                    d = d(:).';
                    h = h(:).';
                    Hr = ray_height(obj, He, theta, d);          % km, NaN beyond the trace
                    k = d > 0 & ~isnan(Hr);
                    J = 0;
                    if any(k)
                        dh = h(k) - 1000 * Hr(k);                % m, vertical, > 0 above the ray (Fig. 9)
                        nu = 0.08168 * dh .* sqrt(fGHz ./ d(k)); % (12a)
                        J = p526_knife_edge_loss(obj, max(nu));  % P.526-16 (31)
                    end
                    Le = 0;
                    Ld = J;
                otherwise
                    error('ld_terrain: method must be ''slantpath'' or ''knifeedge''.');
            end
        end

        function Hr = ray_height(obj, Ht, theta, d)
            %% ray_height Height of the ray towards the space station above sea level
            %
            % Recommendation ITU-R P.619-6, Attachment E
            %
            % For theta <= 5 deg the ray is traced with Eq (51)-(58) and its
            % height interpolated linearly at d; beyond the end of the trace
            % (ray above 10 km) the height is NaN. For theta > 5 deg Eq (59)
            % is evaluated directly.
            %
            % Inputs
            % Variable    Unit     Type     Description
            % Ht          km       float    Altitude of the earth-based station antenna (above sea level)
            % theta       deg      float    Apparent elevation angle of the path
            % d           km       float    Horizontal distances from the earth-based station
            %
            % Outputs:
            % Hr          km       float    Ray height above sea level at d

            d = d(:).';
            if (theta <= 5)
                [Dc, Hrt] = beam_clearance(obj, Ht, theta);
                Hr = interp1(Dc, Hrt, d, 'linear');              % NaN outside the trace
            else
                Hr = Ht + d * tand(theta) + d.^2 / (2*6371);     % (59)
            end
        end


        function y = get_interp2(obj, mapstr, phie, phin)
            %get_inter2 Interpolates the value from Map at a given phie,phin
            %
            %     Input parameters:
            %     mapstr  -   string pointing to the radiometeorological map
            %     phie    -   Longitude, positive to east (deg) [-180, 180]
            %     phin    -   Latitude, positive to north (deg) [-90, 90]
            %     spacing -   Resolution in latitude/longitude (deg)
            %
            %     Output parameters:
            %     y      -    Interpolated value from the radiometeorological mapt at the point (phie,phin)
            %
            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    09SEP24     Ivica Stevanovic, OFCOM         Initial version


            if (phin < -90 || phin > 90)
                error ('Latitude must be within the range -90 to 90 degrees');
            end

            if (phie < -180 || phie > 180)
                error('Longitude must be within the range -180 to 180 degrees');
            end

            errorstr = sprintf(['DigitalMaps_%s() not found. \n' ...
                '\nBefore running get_interp2, make sure to: \n' ...
                '    1. Download and extract the required maps to ./private/maps:\n' ...
                '        - From ITU-R P.452-18: DN50.TXT\n' ...
                '    2. Run the script initiate_digital_maps.m to generate the necessary functions.\n'], mapstr);


            switch mapstr
                case 'DN50'
                    try
                        map = DigitalMaps_DN50();
                    catch
                        error(errorstr);
                    end
                    nr = 121;
                    nc = 241;
                    spacing = 1.5;
                    % lat starts with 90
                    latitudeOffset = 90 - phin;
                    % lon starts with 0
                    longitudeOffset = phie;
                    if phie < 0
                        longitudeOffset = phie + 360;
                    end


              
                otherwise

                    error('Error in function call. Uknown map: %s.\n',mapstr);
            end

            latitudeIndex  = floor(latitudeOffset / spacing)  + 1;
            longitudeIndex = floor(longitudeOffset / spacing) + 1;

            latitudeFraction  = (latitudeOffset / spacing)  - (latitudeIndex  - 1);
            longitudeFraction = (longitudeOffset / spacing) - (longitudeIndex - 1);

            val_ul = map(latitudeIndex, longitudeIndex);
            val_ur = map(latitudeIndex, min(longitudeIndex + 1, nc));
            val_ll = map(min(latitudeIndex + 1, nr), longitudeIndex);
            val_lr = map(min(latitudeIndex + 1, nr), min(longitudeIndex + 1, nc));

            y1 = longitudeFraction  * ( val_ur - val_ul ) + val_ul;
            y2 = longitudeFraction  * ( val_lr - val_ll ) + val_ll;
            y  = latitudeFraction * ( y2 - y1 ) + y1;

            return
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment A to Annex 1                          %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function [Dts, theta_0, psi] = straight_line_e2s(obj, Hs, Ht, phi_s, phi_t, delta)
            %%straight_line_e2s Computes geometry of straigtht-line Earth-space path
            %
            % Recommendation ITU-R P.619-5 Attachment A to Annex 1
            %

            % Inputs
            % Variable    Unit     Type     Description
            % Hs	      km	   float    Altitude of space station, asl
            % Ht          km       float    Altitude of earth-based station, asl
            % phi_s       deg      float    Latitude of sub-satellite point (zero for geostationary satellite)
            % phi_t       deg      float    Latitude of earth-based station
            % delta       deg      float    Difference in longitude between the sub-satellite point and the earth
            %                               based station, limited to less than half a circle, positive when the space
            %                               station is to the east of the earth-based station
            % Outputs:
            %
            % Dts         km       float    Straight-line distance between earth and space stations
            % theta_0     deg      float    Elevation angle above horizontal of the straight-line
            % psi         deg      float    Azimuthal bearing of the straight line eastwards from true North


            % Step 1 Calculate the distances of the space station and the earth-based station
            % from the center of the Earth

            Re = 6371;                                               %(18c)
            Rs = Re + Hs;                                            %(18a)
            Rt = Re + Ht;                                            %(18b)

            % Step2: Calculate Cartesian coordinates of the space station where the axes origin is
            % at the center of the Earth, the Z axis is directed northwards
            % (such that the north pole is on the positive Z axis), and the
            % X axis is in the meridian of the earth-based station:

            X1 = Rs*cosd(phi_s)*cosd(delta);                         %(19a)
            Y1 = Rs*cosd(phi_s)*sind(delta);                         %(19b)
            Z1 = Rs*sind(phi_s);                                     %(19c)

            % Step 3: Rotate the Cartesian axes around the Y axis such that
            % the Z axis passess through the earth-based station, and then
            % move the origin, without rotation, such that the origin coincides
            % with the earth-based station

            X2 = X1*sind(phi_t) - Z1*cosd(phi_t);                    %(20a)
            Y2 = Y1;                                                 %(20b)
            Z2 = Z1*sind(phi_t) + X1*cosd(phi_t) - Rt;               %(20c)

            % Step 4: Calculate the straight-line distance between the
            % earth-based station and the space station

            Dts = sqrt(X2.^2 + Y2.^2 + Z2.^2);                        %(21)

            % Step 5: Calculate the length of the line represented by Dts
            % projected into the X,Y plane

            Gts = sqrt(X2.^2 + Y2.^2);                                %(22)

            % Step 6: Calculate the elevation angle of the straight line
            %from the earth-based station to the space station

            % The Rec defines atan2(x, y) as arctan(x/y), the reverse of
            % MATLAB's atan2d(Y, X) = arctan(Y/X). Read literally, Eq (23)
            % would give the zenith angle; the elevation is the
            % four-quadrant arctan of Z2/Gts (KI-P619-6-004 in the ITU-R
            % P.619-6 notes).

            theta_0 = atan2d(Z2, Gts);                                %(23)

            % Step 7: Initially calculate the azimuthal bearing of the
            % straight line from the earth-based station to the space
            % station relative to true South

            % Four-quadrant arctan of Y2/X2: X2 points south and Y2 east
            % of the earth-based station, so psi is measured from south
            % towards east (KI-P619-6-004)

            psi = atan2d(Y2, X2);                                     %(24)

            % Step 8: Reassign psi to be eastwards from true North by
            % subtracting it from a half-circle. Depending on the
            % implementation of the atan2 function, the bearing may need to
            % be processed into the range (0-360 degrees) The bearing is
            % indeterminate if the elevation angle represents a vertical
            % path

            % atan2d returns (-180, 180], so 180 - psi lies in [0, 360);
            % mod keeps it there. Due south gives 180, due east 90.

            psi = mod(180 - psi, 360);

            % Equation (23) gives the elevation angle of the ray at the
            % earth-based station which would exist in the absence of
            % tropospheric refraction, sometime referred to as the
            % free-space elevation angle. The apparent elevation angle
            % theta can be estimated from theta_0 using equation (25) in
            % Attachment B

            % theta = fs2apparent(obj, theta_0, Ht);
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment B to Annex 1                          %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function theta = fs2apparent(obj, theta_0, Ht)
            %%fs2apparent Computes apparent elevation from free space elevation
            %
            % Recommendation ITU-R P.619-5 Attachment B to Annex 1
            %

            % Inputs
            % Variable    Unit     Type     Description
            % theta_0     deg      float    Free-space elevation angle
            % Ht          km       float    Altitude of the earth-based station, asl
            %
            % Outputs:
            % theta       deg      float    Apparent or actual elevation

            % For an earth-based station at altitude Ht less than 3 km and
            % for theta_0 between -1 and 10 degrees (including) the
            % following estimation holds

            if any(Ht > 3)
                warning ("Earth-based station altitude is higher than 3 km, approximation may not hold");
            end

            % Outside -1 <= theta_0 <= 10 the denominator of (26) can reach
            % zero (at about -4.74 and -9.79 deg for Ht = 0)
            if any(theta_0 < -1 | theta_0 > 10)
                warning ("Free-space elevation angle outside -1 to 10 degrees, approximation may not hold");
            end

            Tfs1 = 1.728   + 0.5411*theta_0  + 0.03723*theta_0.^2;   %(26a)
            Tfs2 = 0.1815  + 0.06272*theta_0 + 0.01380*theta_0.^2;   %(26b)
            Tfs3 = 0.01727 + 0.008288*theta_0;                       %(26c)

            tau_fs = 1.0./(Tfs1 + Tfs2 .* Ht + Tfs3 .* Ht.^2);        %(26)

            theta = theta_0 + tau_fs;                                 %(25)
        end

        function theta_0 = apparent2fs(obj, theta, Ht)
            %%apparent2fs Computes free space elevation from the apparent elevation
            %
            % Recommendation ITU-R P.619-5 Attachment B to Annex 1
            %

            % Inputs
            % Variable    Unit     Type     Description
            % theta       deg      float    Apparent or actual elevation
            % Ht          km       float    Altitude of the earth-based station, asl
            %
            % Outputs:
            % theta_0     deg      float    Free-space elevation angle

            T1 = 1.314   + 0.6437*theta  + 0.02869*theta.^2;         %(28a)
            T2 = 0.2305  + 0.09428*theta + 0.01096*theta.^2;         %(28b)
            T3 = 0.008583;                                           %(28c)

            tau = 1.0./(T1 + T2 .* Ht + T3 .* Ht.^2);                 %(28)

            theta_0 = theta - tau;                                    %(27)

            % Equation (28) inverts equation (26), whose stated range is
            % Ht <= 3 km and -1 <= theta_0 <= 10 deg. Its denominator can
            % reach zero below that range (about -2.27 deg apparent for Ht = 0)
            if any(Ht > 3 | theta_0 < -1 | theta_0 > 10)
                warning ("Result outside Ht <= 3 km and -1 <= theta_0 <= 10 degrees, approximation may not hold");
            end
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment C to Annex 1                          %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Ag = atm_gaseous_attenuation(obj, fGHz, e2sflag, He, Hs, phi_e, phi_s, Dphi, atm_type)
            %%atm_gaseous_attenuation Computes attenuation due to atmospheric gases
            %
            % Recommendation ITU-R P.619-5 Annex C
            %
            % This function sets up the slant-path layer geometry and atmospheric
            % profiles, then delegates to atm_attenuation_E2s or atm_attenuation_s2E
            % depending on the propagation direction.
            %
            % ISSUE: This procedure does not seem to have time-percentage
            % dependency that is implied in equation (14).
            %
            % Inputs
            % Variable    Unit     Type     Description
            % fGHz        GHz      float    Frequency
            % e2sflag     -        bool     If true:  Earth-to-space direction,
            %                               If false: space-to-Earth direction
            % He          km       float    Height of Earth station (above mean sea level)
            % Hs          km       float    Height of space-based station (above mean sea level)
            %                               Internally capped at 100 km as required by ITU-R P.676
            %                               and standard atmosphere models
            % phi_e       deg      float    Elevation angle of the main beam of the earth based station antenna
            % phi_s       deg      float    Elevation angle of the main beam of the space-based station antenna
            % Dphi        deg      float    Half-power beamwidth for
            %                               the space based station antenna if e2sflag = true, or
            %                               the Earth based station antenna if e2sflag = false
            % atm_type    n.u.     int      Type of standard atmosphere from ITU-R P.835
            %                               1  - ITU-R P.835 mean annual global reference atmosphere
            %                               2  - ITU-R P.835 low-latitude reference atmosphere
            %                               31 - ITU-R P.835 summer mid-latitude reference atmosphere
            %                               32 - ITU-R P.835 winter mid-latitude reference atmosphere
            %                               41 - ITU-R P.835 summer high-latitude reference atmosphere
            %                               42 - ITU-R P.835 winter high-latitude reference atmosphere
            %
            % Outputs:
            %
            % Ag          dB       float    Total gaseous attenuation along the slant path

            % Find lower and upper boundaries for each layer in the path
            % between earth station and the space station
            h_atm = p676_slant_path_geometry16(obj, He, Hs);

            % Compute the midpoint for each layer
            hmid = 0.5 * (h_atm(1:end-1) + h_atm(2:end));

            % Compute T, P, rho, n profiles at midpoint of each layer
            [T, P, rho, n] = p835_std_atm_profiles(obj, hmid, atm_type);

            if (e2sflag)
                Ag = atm_attenuation_E2s(obj, fGHz, He, Hs, phi_e, phi_s, Dphi, h_atm, rho, T, P, n, true, atm_type);
            else
                Ag = atm_attenuation_s2E(obj, fGHz, He, Hs, phi_e, phi_s, Dphi, h_atm, rho, T, P, n, true);
            end

        end

        function Ag = atm_attenuation_s2E(obj, f, He, Hs, phi_e, phi_s, Dphi_e, h, rho, T, P, n, std_atm)
            %%atm_attenuation_s2E Computes attenuation along space-Earth path (Descending ray)
            %
            % Recommendation ITU-R P.619-5 Attachment C.4 to Annex 1
            %

            % Inputs
            % Variable    Unit     Type     Description
            % f           GHz      float    Frequency
            % He	      km	   float    Height of Earth station (above mean sea level)
            % Hs          km       float    Height of space-based station (above mean sea level)
            % phi_e       deg      float    Elevation angle of the main beam of the earth based station antenna
            % phi_s       deg      float    Elevation angle of the main beam of the space-based station antenna
            % Dphi_e      deg      float    Half-power beamwidth of the earth based station antenna
            % h           km       float    Vector of radial heights of atmospheric layers (length N+1)
            % rho         g/m^3    float    Vector of atmospheric water-vapour density height profile (length N)
            % T           K        float    Vector of atmospheric temperature height profile (length N)
            % P           hPa      float    Vector of atmospheric pressure height profile (length N)
            % n           n.u.     float    Vector of atmospheric refractive index height profile (length N)
            % std_atm     n.u.     bool     true if standard atmosphere is used, false otherwise
            %
            % Outputs:
            %
            % Ag          dB       float    Attenuation along space-Earth path

            % TODO: Check if this combines well with other
            % loss mechanisms
            Ag = 1e20;

            Reff = 6371;
            re = He + Reff;
            rs = Hs + Reff;
            r = h + Reff;
            rn1 = r(2:end);
            rn  = r(1:end-1);

            ns = n(end);
            ne = n(1);

            N = length(P);

            % atmospheric water vapor partial pressure height profile

            e = rho .* T / 216.7;

            % dry atmospheric pressure profile

            Pd = P - e;

            % Step by step procedure

            % Only if a nadir path phi_s ~= -90 compute Steps 1-3

            if (phi_s ~= -90)

                % Step 1: Use Snell's law in polar coordinates to calculate the
                % incident elevation angle phi_ce, in degrees, at the earth
                % station antenna as given in equation (35)

                % An argument above 1 means the ray from the space station
                % cannot reach the earth station height: stop. Values
                % within rounding of 1 are clamped (phi_ce = 0).

                arg = (rs*ns)/(re*ne)*cosd(phi_s);

                if (arg > 1 + 1e-9)
                    Ag = 1e20;
                    return
                end

                phi_ce = acosd(min(arg, 1));                          %(35)

                % Step 2: Determine if the calculated elevation angle phi_ce is
                % within the beamwidth of the earth station antenna. If yes,
                % proceed to Step 3, otherwise stop

                if abs(phi_ce - phi_e) > Dphi_e/2.0

                    

                    % TODO: Check if this combines well with other
                    % loss mechanisms
                    Ag = 1e20;

                    return

                end

                % Step 3: Determine if the line-of-sight between the two
                % antennas is free from ducting. If a standard atmosphere
                % is being used, ducting does not occur

                if (~std_atm)

                    eq37 = ((rs * ns) ./ (r .* n) ) * cosd(phi_s);

                    kk = find( eq37 >= 1, 1);

                    if (~isempty( kk ))

                        Ag = 1e20;

                        return
                    end

                end

            end

            % Steps 4 to 6 apply to every path that passes Steps 1 to 3,
            % and to the nadir path, which skips them

            % Step 4: Calculate the length of the slant path lns within
            % each layer from equation (34)

            d2 = ( ns ./ n * rs * cosd(phi_s) ).^2;
            lns = sqrt( rn1.^2 - d2 ) - sqrt( rn.^2  - d2);       %(34)

            Ag = 0;

            for i = 1:N

                % Step 5: Calculate the atmospheric specific attenuation
                % gamma_n within each layer in terms of the atmospheric
                % parameters within the layer from equation (1) of Annex 1
                % of Recommendation ITU-R P.676

                [gamma_0, gamma_w] = p676d11_ga(obj, f, Pd(i), rho(i), T(i));

                % Step 6: Calculate the total gaseous attenuation along
                % the space-Earth slant path from equation (33)

                Ag = Ag + (gamma_0 + gamma_w) * lns(i);

            end

            return

        end

        function Ag = atm_attenuation_E2s(obj, f, He, Hs, phi_e, phi_s, Dphi_s, h, rho, T, P, n, std_atm, atm_type)
            %%atm_attenuation_E2s Computes attenuation along Earth-space paths (Ascending ray)
            %
            % Recommendation ITU-R P.619-5 Attachment C.5 to Annex 1
            %

            % Inputs
            % Variable    Unit     Type     Description
            % f           GHz      float    Frequency
            % He	      km	   float    Height of Earth station (above mean sea level)
            % Hs          km       float    Height of space-based station (above mean sea level)
            % phi_e       deg      float    Elevation angle of the main beam of the earth based station antenna
            % phi_s       deg      float    Elevation angle of the main beam of the space-based station antenna
            % Dphi_s      deg      float    Half-power beamwidth of the space based station antenna
            % h           km       float    Vector of radial heights of atmospheric layers (length N+1)
            % rho         g/m^3    float    Vector of atmospheric water-vapour density height profile (length N)
            % T           K        float    Vector of atmospheric temperature height profile (length N)
            % P           hPa      float    Vector of atmospheric pressure height profile (length N)
            % n           n.u.     float    Vector of atmospheric refractive index height profile (length N)
            % std_atm     n.u.     bool     true if standard atmosphere is used, false otherwise
            % atm_type    n.u.     int      1  - ITU-R P.835 mean annual global reference atmosphere
            %                               2  - ITU-R P.835 low-latitude reference atmosphere
            %                               31 - ITU-R P.835 summer mid-latitude reference atmosphere
            %                               32 - ITU-R P.835 winter mid-latitude reference atmosphere
            %                               41 - ITU-R P.835 summer high-latitude reference atmosphere
            %                               42 - ITU-R P.835 winter high-latitude reference atmosphere
            %
            %
            % Outputs:
            %
            % Ag          dB       float    Attenuation along Earth-space path

            % TODO: Check if this combines well with other
            % loss mechanisms
            Ag = 1e20;

            Reff = 6371;
            re = He + Reff;
            rs = Hs + Reff;
            r = h + Reff;
            rn1 = r(2:end);
            rn  = r(1:end-1);

            ns = n(end);
            ne = n(1);

            N = length(P);

            % atmospheric water vapor partial pressure height profile

            e = rho .* T / 216.7;

            % dry atmospheric pressure profile

            Pd = P - e;

            if (phi_e >= 0)

                % Case 1

                % Step by step procedure

                % Steps 1-3 are skipped for a zenith path, phi_e = 90 (the
                % Rec says "nadir"; KI-P619-6-009)

                if (phi_e ~= 90)

                    % Step 1: Use Snell's law in polar coordinates to calculate the
                    % incident elevation angle phi_cs, in degrees, at the soace
                    % station antenna as given in equation (41)

                    % An argument above 1 means the ray cannot reach the
                    % space station height: stop. Values within rounding
                    % of 1 are clamped (phi_cs = 0).

                    arg = (re*ne)/(rs*ns)*cosd(phi_e);

                    if (arg > 1 + 1e-9)
                        Ag = 1e20;
                        return
                    end

                    phi_cs = acosd(min(arg, 1));                      %(41)

                    % Step 2: Determine if the calculated elevation angle phi_cs is
                    % within the beamwidth of the space station antenna. If yes,
                    % proceed to Step 3, otherwise stop

                    if abs(phi_cs - phi_s) > Dphi_s/2.0
                        % TODO: Check if this combines well with other
                        % loss mechanisms
                        Ag = 1e20;
                        return
                    end

                    % Step 3: Determine if the line-of-sight between the two
                    % antennas is free from ducting. If a standard atmosphere
                    % is being used, ducting does not occur

                    if (~std_atm)
                        eq43 = ((rs * ns) ./ (r .* n) ) * cosd(phi_s);
                        kk = find( eq43 >= 1, 1);
                        if (~isempty( kk ))
                            % TODO: Check if this combines well with other
                            % loss mechanisms
                            Ag = 1e20;
                            return
                        end
                    end
                end

                % Step 4: Calculate the length of the slant path lns within
                % each layer from equation (34)

                d2 = ( ne ./ n * re * cosd(phi_e) ).^2;
                lne = sqrt( rn1.^2 - d2 ) - sqrt( rn.^2  - d2);       %(40)

                Ag = 0;

                for i = 1:N

                    % Step 5: Calculate the atmospheric specific attenuation
                    % gamma_n within each layer in terms of the atmospheric
                    % parameters within the layer from equation (1) of Annex 1
                    % of Recommendation ITU-R P.676

                    [gamma_0, gamma_w] = p676d11_ga(obj, f, Pd(i), rho(i), T(i));

                    % Step 6: Calculate the total gaseous attenuation along
                    % the space-Earth slant path from equation (39)

                    Ag = Ag + (gamma_0 + gamma_w) * lne(i);

                end

                return

            else % Case 2: phi_e < 0

                % In this case, the attenuation in equation (29) can be
                % calculated as the sum of two paths, one from the height of
                % the earth station to a virtual terminal at the minimum
                % altitude height Hmin and one from the virtual terminal to
                % the space station

                % This subroutine assumes that the first order derivative of
                % the atmospheric refractive index w.r.t. altitude is not
                % given. For that reason equation (45) is solved using
                % iterative method as given in Recommendation ITU-R P.676.
                % Only standard atmospheres are used

                if (~std_atm)

                    error('Case 2 is implemented only for standard atmospheres');

                end

                % Step 1: Solve transcendental equation (45) using iterative method
                % following Recommendation ITU-R P.676

                Hmin = solve45(obj, He, phi_e, atm_type);

                % Step 2: Upon determining the value of Hmin, a virtual
                % terminal with zero elevation angle can be treated as if it
                % were at this altitude:
                % one propagation path extending from the Earth-based
                % transmitter to the virtual terminal to account for the
                % first term of equation (44)
                % one propagation path extending from the virtual terminal
                % to the space-based receiver to account for the second term
                % of equation (44)

                % TODO: Resolve the following ISSUE:
                % 1 - the beamwidth of the virtual terminal is not defined in the Recommendation
                %     It is assumed to be 180 degrees to make sure the calculated elevation angle is always
                %     within the half-power beamwidth of the virtual
                %     terminal -> not needed when using P.676 defined paths
                % 2 - Profiles rho, T, P, n need to be recalculated
                %     for h = Hmin, He and then Hmin, Hs?
                % 3 - P.676 defines the two paths as follows:
                %     Path1 is the gaseous attenuation betwee a virtual earth station at height hG and
                %     the actual earth station at a height of h1 at an apparent elevation antle of 0 degs
                %     Path2 is the gaseous attenuation between a virtual earth station at height hG and the maximum
                %     atmospheric height (typically 100 km) at an apparent elevation angle of 0 deg
                %     P.619 defines the two paths as follows (slightly different to P.676)
                %     Path1 is extending from the earth-based transmitter to the virtual terminal to account for the first
                %     term of equation (44). If Hmin = hG < h1 = He, we cannot use the method in Case 1 as the path is descending
                %     Path2 is extending from the virtual terminal to the
                %     space-based receiver to account for the second term
                %     of equation (44)
                %     Here we assume Hmin < He < Hs and follow P.676

                % find lower and upper boundaries for each layer in path 1

                h = p676_slant_path_geometry16(obj, Hmin, He);

                % compute the midpoint for each layer

                hmid = 0.5*( h(1:end-1) + h(2:end));

                % compute T, P, rho, n profiles at midpoint of each layer

                [T, P, rho, n] = p835_std_atm_profiles(obj, hmid, atm_type);

                % compute the gaseous attenuation for path 1
                % The ray leaves the virtual terminal at zero elevation and
                % reaches the earth station at elevation -phi_e, which is
                % where the earth station beam points (reversed), so the
                % beamwidth test is passed with an unrestricted beamwidth.
                % The space station beamwidth is tested on path 2.

                Ag1 = atm_attenuation_E2s(obj, f, Hmin, He, 0, -phi_e, 360, h, rho, T, P, n, std_atm, atm_type);

                % find lower and upper boundaries for each layer in path 1

                h = p676_slant_path_geometry16(obj, Hmin, Hs);

                % compute the midpoint for each layer

                hmid = 0.5*( h(1:end-1) + h(2:end));

                % compute T, P, rho, n profiles at midpoint of each layer

                [T, P, rho, n] = p835_std_atm_profiles(obj, hmid, atm_type);

                % compute the gaseous attenuation for path 2

                Ag2 = atm_attenuation_E2s(obj, f, Hmin, Hs, 0, phi_s, Dphi_s, h, rho, T, P, n, std_atm, atm_type);

                % compute the total gaseous attenuation

                Ag = Ag1 + Ag2;

                return

            end

            return

        end

        function [Hmin, err] = solve45(obj, He, phi_e, atm_type, pH)
            %%solve45 Solves iteratively equation (45) from P.619-5
            %
            % Recommendation ITU-R P.619-5, Equation (45), terminated by
            % equation (47) of Recommendation ITU-R P.619-6
            %
            % Inputs
            % Variable    Unit     Type     Description
            % He          km	   float    Geometric height of the earth station
            % phi_e       deg      float    Elevation angle of the main beam of the earth based station antenna
            % atm_type    n.u.     int      1  - ITU-R P.835 mean annual global reference atmosphere
            %                               2  - ITU-R P.835 low-latitude reference atmosphere
            %                               31 - ITU-R P.835 summer mid-latitude reference atmosphere
            %                               32 - ITU-R P.835 winter mid-latitude reference atmosphere
            %                               41 - ITU-R P.835 summer high-latitude reference atmosphere
            %                               42 - ITU-R P.835 winter high-latitude reference atmosphere
            % pH          n.u.     float    (optional) accuracy of Hmin is 10^-pH, equation (47);
            %                               typically 5 to 10, default 8
            % Outputs:
            % Hmin        km       float    Altitude of the virtual terminal where the radio beam is parallel to the Earth's surface
            % err         km       float    Change in Hmin at the last iteration

            if (nargin < 5 || isempty(pH))
                pH = 8;
            end

            nmax = 100;   % safeguard on the number of iterations

            Reff = 6371;

            [~, ~, ~, ne] = p835_std_atm_profiles(obj, He, atm_type);

            C = (Reff + He) * ne * cosd(phi_e);

            Hmin_new = He;
            converged = false;

            for i = 1:nmax

                Hmin_old = Hmin_new;

                if (Hmin_old < 0)
                    error('solve45: Hmin falls below 0 km (the ray meets the Earth); Case 2 cannot be applied for He = %g km and phi_e = %g deg.', He, phi_e);
                end

                [~, ~, ~, nmin] = p835_std_atm_profiles(obj, Hmin_old, atm_type);

                Hmin_new = C / nmin - Reff;

                % Termination criterion, equation (47)
                if abs(Hmin_new - Hmin_old) <= abs(Hmin_new + Hmin_old) * 10^(-pH)
                    converged = true;
                    break
                end

            end

            if (~converged)
                warning('solve45: equation (47) not satisfied after %d iterations.', nmax);
            end

            if (Hmin_new < 0)
                error('solve45: Hmin falls below 0 km (the ray meets the Earth); Case 2 cannot be applied for He = %g km and phi_e = %g deg.', He, phi_e);
            end

            Hmin = Hmin_new;
            err = Hmin_new - Hmin_old;

            return

        end

        function [T, P, rho] = p835_reference_atmosphere(obj, h)
            %% p835_reference Computes T, P, rho height profiles for mean annual global reference atmosphere
            %
            % Recommendation ITU-R P.835-7 Annex 1, §1.1
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Vector of geometric heights
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile
            
            
            if( min(h) < 0 || max(h) > 100 )

                error('Geometric heights must be within the range 0, 100 km.')

            end

            if isrow(h)
                h = h.';
            end

            T = zeros(size(h));
            P = zeros(size(h));


            kk = (0 <= h & h <= 86);

            % first height regime

            % Convert geometric height to geopotential height (1a)

            hp = 6356.766 .* h(kk) ./ (6356.766 + h(kk));

            %if (0 <= hp && hp <= 11 )
            ll = (0 <= hp & hp <= 11);

            T(ll)  = 288.15 - 6.5 * hp(ll);                  %(2a)
            P(ll) = 1013.25.*(288.15./(288.15-6.5*hp(ll))).^(-34.1632/6.5);
            %(3a)

            ll = ( hp > 11 & hp <= 20 );

            T(ll) = 216.65;                             %(2b)
            P(ll) = 226.3226.*exp(-34.1632.*(hp(ll)-11)./216.65);
            %(3b)

            ll = (hp> 20 & hp <= 32);

            T(ll) = 216.65 + (hp(ll) - 20);                 %(2c)
            P(ll) = 54.74980.*(216.65./(216.65+hp(ll)-20)).^(34.1632);
            %(3c)


            ll = (hp > 32 & hp <= 47);

            T(ll) = 228.65 + 2.8 * (hp(ll) - 32);           %(2d)
            P(ll) = 8.680422.*(228.65./(228.65+2.8.*(hp(ll)-32))).^(34.1632/2.8);
            %(3d)

            ll = (hp > 47 & hp <= 51);

            T(ll) = 270.65;                             %(2e)
            P(ll) = 1.109106.*exp(-34.1632.*(hp(ll)-47)./270.65);  %(3e)

            ll = (hp > 51 & hp <= 71);

            T(ll) = 270.65 - 2.8 * (hp(ll) - 51);           %(2f)
            P(ll) = 0.6694167.*(270.65./(270.65-2.8.*(hp(ll)-51))).^(-34.1632/2.8);
            %(3f)

            ll = (hp > 71);

            T(ll) = 214.65 - 2.0 * (hp(ll) - 71);           %(2g)
            P(ll) = 0.03956649.*(214.65./(214.65-2.0.*(hp(ll)-71))).^(-34.1632/2.0);
            %(3g)


            % Second height regime

            ll = (h >= 86 & h <= 91);

            T(ll)  = 186.8673;                           %(4a)

            ll = (h > 91 & h <= 100);

            T(ll) = 263.1905 - 76.3232 * sqrt(1-((h(ll)-91)/19.9429).^2);
            %(4b)

            a0 = 95.571899;
            a1 = -4.011801;
            a2 = 6.424731e-2;
            a3 = -4.789660e-4;
            a4 = 1.340543e-6;

            ll = (h > 86 & h <= 100);

            P(ll) = exp(a0 + a1.*h(ll) + a2.*h(ll).^2 + a3.*h(ll).^3 + a4.*h(ll).^4);   %(5)



            % Section 1.2: Water-vapour density (ITU-R P.835-7 Annex 1, §1.2)
            rho0 = 7.5;      % g/m^3
            h0   = 2;        % km
            K    = 216.7;    % P.835 constant
            tau  = 2e-6;     % e/P threshold

            % Exponential profile
            rho_exp = rho0 .* exp(-h ./ h0);

            % e / P
            e         = rho_exp .* T ./ K;
            e_over_P  = e ./ P;

            % Find the first index where e(Z)/P(Z) < 2e-6
            idx_transition = find(e_over_P < tau, 1, 'first');

            % Start with exponential everywhere
            rho = rho_exp;

            if ~isempty(idx_transition)
                % From the transition index upwards, use the algorithmic definition
                mask = (1:numel(h)) >= idx_transition;
                rho(mask) = tau .* P(mask) .* K ./ T(mask);
            end



        end

        function [T, P, rho] = p835_low_latitude_annual_reference(obj, h)
            %% p835_s2 Computes T, P, rho height profiles for low-latitude annual reference atmosphere
            % For low latitudes (15 deg) the following profiles may be used
            % for all four seasons
            %
            % Recommendation ITU-R P.835-7 Annex 2 §1.1
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Vector of geometric heights
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile

            if (min(h) < 0 || max(h) >100)
                error ('Geometric heights must be within the range 0-100 km');
            end

            if isrow(h)
                h = h.';
            end

            T = zeros(size(h));
            P = zeros(size(h));
            rho = zeros(size(h));

            kk = (0 <= h & h < 17);

            T(kk) = 300.4222 - 6.3533*h(kk)  + 0.005886 * h(kk).^2;

            kk = (h>=17 & h < 47);

            T(kk) = 194 + (h(kk)-17)*2.533;

            kk = (h>= 47 & h < 52);

            T(kk) = 270;

            kk = (h >= 52 & h < 80);

            T(kk) = 270 - (h(kk)-52)*3.0714;

            kk = (h >= 80 & h <= 100);

            T(kk) = 184;



            kk = (0 <= h & h <= 10);

            P(kk) = 1012.0306 - 109.0338 * h(kk) + 3.6316 * h(kk).^2;

            kk = ( h > 10 & h <= 72);

            P10 = 1012.0306 - 109.0338 * 10 + 3.6316 * 100;
            P(kk) = P10.*exp(-0.147*(h(kk)-10));

            kk = (h > 72 & h <= 100);

            P10 = 1012.0306 - 109.0338 * 10 + 3.6316 * 100;
            P72 = P10*exp(-0.147*(72-10));
            P(kk) = P72.*exp(-0.165*(h(kk)-72));


            kk = ( 0  <= h & h <= 15);

            rho(kk) = 19.6542.*exp(-0.2313.*h(kk) - 0.1122.*h(kk).^2 + 0.01351.*h(kk).^3 - 0.0005923.*h(kk).^4);

            kk = ( h > 15 & h <= 100);
            rho(kk) = 0;


        end

        function [T, P, rho] = p835_mid_latitude_summer_reference(obj, h)
            %% p835_mid_latitude_summer_reference Computes T, P, rho height profiles for summer mid-latitude reference atmosphere
            % Mid-latitudes (45 deg N)
            %
            % Recommendation ITU-R P.835-7 Annex 2 §1.2.1
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Vector of geometric heights
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile

            if (min(h) < 0 || max(h) >100)
                error ('Geometric heights must be within the range 0-100 km');
            end

            if isrow(h)
                h = h.';
            end

            T = zeros(size(h));
            P = zeros(size(h));
            rho = zeros(size(h));

            kk = (0 <= h & h < 13);

            T(kk) = 294.9838 - 5.2159*h(kk)  - 0.07109 * h(kk).^2;

            kk = (h >=13 & h < 17);

            T(kk) = 215.15;

            kk = (h >=17 & h < 47);

            T(kk) = 215.15.*exp((h(kk)-17).*0.008128);

            kk = (h >= 47 & h < 53);

            T(kk) = 275;

            kk = (h >= 53 & h < 80);

            T(kk) = 275 + 111.57755*(1-exp(0.0237*(h(kk)-53)));

            kk = (h >= 80 & h <= 100);

            T(kk) = 175;

            kk = (0 <= h & h <= 10);

            P(kk) = 1012.8186 - 111.5569 * h(kk) + 3.8646 * h(kk).^2;

            kk = (h > 10 & h <= 72);

            P10 = 1012.8186 - 111.5569 * 10 + 3.8646 * 100;
            P(kk) = P10*exp(-0.147*(h(kk)-10));

            kk = (h > 72 & h <= 100);

            P10 = 1012.8186 - 111.5569 * 10 + 3.8646 * 100;
            P72 = P10*exp(-0.147*(72-10));
            P(kk) = P72*exp(-0.165*(h(kk)-72));


            kk = ( 0  <= h & h <= 15);

            rho(kk) = 14.3542*exp(-0.4174*h(kk) - 0.02290*h(kk).^2 + 0.001007*h(kk).^3);

            kk = (h > 15 & h <=100);

            rho(kk) = 0;



        end


        function [T, P, rho] = p835_mid_latitude_winter_reference(obj, h)
            %% p835_mid_latitude_winter_reference Computes T, P, rho height profiles for winter mid-latitude reference atmosphere
            % Mid-latitudes (45 deg N)
            %
            % Recommendation ITU-R P.835-7 Annex 2 §1.2.2
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Vector of geometric heights
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile

            if (min(h) < 0 || max(h) >100)
                error ('Geometric heights must be within the range 0-100 km');
            end

            if isrow(h)
                h = h.';
            end

            T = zeros(size(h));
            P = zeros(size(h));
            rho = zeros(size(h));
            
            kk = (0 <= h & h < 10);

            T(kk) = 272.7241 - 3.6217*h(kk)  - 0.1759 * h(kk).^2;

            kk = (h >=10 & h < 33);

            T(kk) = 218;

            kk = ( h >= 33 &h < 47);

            T(kk) = 218 + (h(kk)-33)*3.3571;

            kk = (h >= 47 & h < 53);

            T(kk) = 265;

            kk =  (h >= 53 & h < 80);

            T(kk) = 265 - (h(kk)-53)*2.0370;

            kk =  (h >=80 & h <= 100);

            T(kk) = 210;



            kk = (0 <= h & h <= 10);

            P(kk) = 1018.8627 - 124.2954 * h(kk) + 4.8307 * h(kk).^2;

            kk = (h > 10 & h <= 72);

            P10 = 1018.8627 - 124.2954 * 10 + 4.8307 * 100;
            P(kk) = P10*exp(-0.147*(h(kk)-10));

            kk = (h > 72 & h <= 100);

            P10 = 1018.8627 - 124.2954 * 10 + 4.8307 * 100;
            P72 = P10*exp(-0.147*(72-10));
            P(kk) = P72*exp(-0.155*(h(kk)-72));


            kk = ( 0  <= h & h <= 10);

            rho(kk) = 3.4742*exp(-0.2697*h(kk) - 0.03604*h(kk).^2 + 0.0004489*h(kk).^3);

            kk = (h > 10 & h<=100);
            rho(kk) = 0;


        end


        function [T, P, rho] = p835_high_latitude_summer_reference(obj, h)
            %% p835_high_latitude_summer_reference Computes T, P, rho height profiles for summer high-latitude reference atmosphere
            % High-latitudes (60 deg N)
            %
            % Recommendation ITU-R P.835-7 Annex 2 §1.3.1
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Vector of geometric heights
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile

            if (min(h) < 0 || max(h) >100)
                error ('Geometric heights must be within the range 0-100 km');
            end

            if isrow(h)
                h = h.';
            end

            T = zeros(size(h));
            P = zeros(size(h));
            rho = zeros(size(h));

            kk = (0 <= h & h < 10);

            T(kk) = 286.8374 - 4.7805*h(kk)  - 0.1402 * h(kk).^2;

            kk = (h >=10 & h < 23);

            T(kk) = 225;

            kk = (h >= 23 & h < 48);

            T(kk) = 225*exp( (h(kk)-23)*0.008317 );

            kk = (h >=48 & h < 53);

            T(kk) = 277;

            kk = (h >= 53 & h < 79);

            T(kk) = 277 - (h(kk)-53)*4.0769;

            kk = (h >=79 & h <= 100);

            T(kk) = 171;



            kk = (0 <= h & h <= 10);

            P(kk) = 1008.0278 - 113.2494 * h(kk) + 3.9408 * h(kk).^2;

            kk = (h > 10 & h <= 72);

            P10 = 1008.0278 - 113.2494 * 10 + 3.9408 * 100;
            P(kk) = P10*exp(-0.140*(h(kk)-10));

            kk = (h > 72 & h <= 100);

            P10 = 1008.0278 - 113.2494 * 10 + 3.9408 * 100;
            P72 = P10*exp(-0.140*(72-10));
            P(kk) = P72*exp(-0.165*(h(kk)-72));


            kk = ( 0  <= h & h <= 15);

            rho(kk) = 8.988*exp(-0.3614*h(kk) - 0.005402*h(kk).^2 - 0.001955*h(kk).^3);

            kk = (h > 15 & h <= 100);

            rho(kk) = 0;



        end

        function [T, P, rho] = p835_high_latitude_winter_reference(obj, h)
            %% p835_high_latitude_winter_reference Computes T, P, rho height profiles for winter high-latitude reference atmosphere
            % High-latitudes (60 deg N)
            %
            % Recommendation ITU-R P.835-7 Annex 2 §1.3.2
            %

            % Inputs
            % Variable    Unit     Type     Description
            % h	          km	   float    Geometric height
            %
            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Water vapour profile


            if (min(h) < 0 || max(h) >100)
                error ('Geometric heights must be within the range 0-100 km');
            end

            T = zeros(size(h));
            P = zeros(size(h));
            rho = zeros(size(h));

            kk = (0 <= h & h < 8.5);

            T(kk) = 257.4345 + 2.3474*h(kk) - 1.5479 * h(kk).^2 + 0.08473 * h(kk).^3;

            kk = (h >= 8.5 & h < 30);

            T(kk) = 217.5;

            kk = (h >= 30 & h < 50);

            T(kk) = 217.5 + ( (h(kk)-30)*2.125 );

            kk = (h >= 50 & h < 54);

            T(kk) = 260;

            kk = (h >= 54 & h <= 100);

            T(kk) = 260 - (h(kk)-54)*1.667;

            kk = (0 <= h & h <= 10);

            P(kk) = 1010.8828 - 122.2411 * h(kk)+ 4.554 * h(kk).^2;

            kk = (h > 10 & h <= 72);

            P10 = 1010.8828 - 122.2411 * 10 + 4.554 * 100;
            P(kk) = P10*exp(-0.147*(h(kk)-10));

            kk = (h > 72 & h <= 100);

            P10 = 1010.8828 - 122.2411 * 10 + 4.554 * 100;
            P72 = P10*exp(-0.147*(72-10));
            P(kk) = P72*exp(-0.150*(h(kk)-72));


            kk = ( 0  <= h & h <= 10);

            rho(kk) = 1.2319*exp(0.07481*h(kk) - 0.0981*h(kk).^2 + 0.00281*h(kk).^3);

            kk = (h > 10 & h <= 100);
            rho(kk) = 0;


            %Column vectors
            T = T.';
            P = P.';
            rho = rho.';


        end



        function [T, P, rho, n] = p835_std_atm_profiles(obj, h, atm_type)
            %% std_atm_profiles Computes T, P, rho, n profiles for a vector of heights h for std atmospheres
            %
            % Recommendation ITu-R P.835-7, Annex 1 and 3
            % Recommendation ITU-R P.453-14
            % Inputs
            % Variable    Unit     Type     Description
            % h           km       float    Vector of geometric heights
            % atm_type    n.u.     int      1  - ITU-R P.835 mean annual global reference atmosphere
            %                               2  - ITU-R P.835 low-latitude reference atmosphere
            %                               31 - ITU-R P.835 summer mid-latitude reference atmosphere
            %                               32 - ITU-R P.835 winter mid-latitude reference atmosphere
            %                               41 - ITU-R P.835 summer high-latitude reference atmosphere
            %                               42 - ITU-R P.835 winter high-latitude reference atmosphere

            % Outputs:
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    water-vapour density profile
            % n           -        float    Atmospheric radio refractive index profile

            if (atm_type == 1)

                [T, P, rho] = p835_reference_atmosphere(obj, h);

            elseif (atm_type == 2)

                [T, P, rho] = p835_low_latitude_annual_reference(obj, h);

            elseif (atm_type == 31)

                [T, P, rho] = p835_mid_latitude_summer_reference(obj, h);

            elseif (atm_type == 32)

                [T, P, rho] = p835_mid_latitude_winter_reference(obj, h);

            elseif (atm_type == 41)

                [T, P, rho] = p835_high_latitude_summer_reference(obj, h);

            elseif (atm_type == 42)

                [T, P, rho] = p835_high_latitude_winter_reference(obj, h);

            else

                error('This function is only defined for standard atmospheres from Rec. ITU-R P.835-7');

            end


            n = p453_n(obj, T, P, rho);


            return
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Recommendation ITU-R P.453-14: Formula for refractive index            %
        %  Annex 1, equations (1) and (6)                                         %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function n = p453_n(obj, T, P, rho)
            %%p453_n Computes the atmospheric radio refractive index
            %
            % Recommendation ITU-R P.453-14 §1
            % Recommendation ITU-R P.835-7  §1.2

            % Inputs
            % Variable    Unit     Type     Description
            % T           K        float    Temperature profile
            % P           hPa      float    Pressure profile
            % rho         g/m^3    float    Standard ground-level water-vapour density
            % h           km       float    Vector of geometric heights
            %
            % Outputs:
            % n           -        float    Athmospheric radio refractive index

            % P.835, Section 1.2: Water-vapour pressure

            if(isrow(rho))
                rho = rho.';
            end

            if (isrow(T))
                T = T.';
            end

            if(isrow(P))
                P = P.';
            end

            % Vapour pressure

            e = rho .* T / 216.7;          %(8) P.835

            % Water-vapour density decreases exponentially with increasing
            % altitude, up to an altitude where the mixing ration e(h)/P(h)
            % = 2e-6. Above this altitude, the mixing ration is assumed to
            % be constant

            kk = find(e < 2e-6*P);
         
            e(kk) = 2e-6*P(kk);          % P.835
            %TODO: this condition is mentioned in P.835 but neither in
            %P.619 nor in P.676

            N = 77.6*P./T - 5.6*e./T + 3.75e5 *e./(T.^2);   %(6) P.453

            n = 1 + N*1e-6;                            %(1) P.453

        end


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Recommendation ITU-R P.453-14: Formula for wet term of refractivity      %
        %  Annex 1, equations (4) and (8-9)                                         %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Nwet = p453_Nwet(obj, t, P, H)
            %%p453_Nwet Computes the wet term of the radio refractivity
            %
            % Recommendation ITU-R P.453-14 §1

            % Inputs
            % Variable    Unit     Type     Description
            % t           deg C    float    Temperature at the site
            % P           hPa      float    Total atmospheric pressure
            % H           %        float    Relative humidity (%)

            %
            % Outputs:
            % Nwet           -        float    Athmospheric radio refractive index

            % Recommendation ITU-R P.453-14 Annex 1, equations (4) and (8-9) 

          a = 6.1121;
          b = 18.678;
          c = 257.14;
          d = 234.5;

          EF = 1 + 1e-4 * (7.2 + P * ( 0.0320 + 5.9e-6*t.^2 ) );

          % ISSUE: it is not clear for temperatures below 0 degrees whether
          % EF = EFwater + EFice and for temperatures above 0 degrees EF =
          % EFwater? Here, EF = EFwater is assumed

          es = EF * a * exp((( b - t / d ) * t) /( t + c ));   %(9)

          e = H * es/100;   %(8)

          T = t + 273.15;

          Nwet = 72 * e/T + 3.75e5 * e/T.^2 ;    %(4)

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Recommendation ITU-R P.676-13: Slant path geometry                     %
        %  Annex 1, §2.2.1, equation 15                                           %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function h = p676_slant_path_geometry15(obj)
            %%p676_slant_path_geometry15 Computes a vector of exponentially increasing
            %%layer heights for gaseous attenuation calculation
            %
            % Recommendation ITU-R P.676-14 §2.2.1 (14-15)


            % Inputs
            % Variable    Unit     Type     Description
            %
            % Outputs:
            % h           km       float    Vector of slant path heights

            n = 923;

            i = (1:n).';

            h = 0.0001*(exp(0.01*(i-1))-1)./(exp(0.01)-1);
            h(end) = 100;

        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Recommendation ITU-R P.676-13: Slant path geometry                     %
        %  Annex 1, §2.2.1, equation 16                                           %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function h = p676_slant_path_geometry16(obj, hL, hU)
            %%p676_slant_path_geometry Computes a vector of exponentially increasing
            %%layer heights for gaseous attenuation calculation
            %
            % Recommendation ITU-R P.676-14 §2.2.1 (16)


            % Inputs
            % Variable    Unit     Type     Description
            % hL          km       float    Lower height of the slant path
            % hU          km       float    Upper height of the slant path
            %
            % Outputs:
            % h           km       float    Vector of slant path heights
            
            % if(hU > 100 || hL <0)
            %     error('The heights must be 0 <= hL < hU < 100 km');
            % end

            iL = floor(100*log(1e4*hL*(exp(0.01)-1)+1)+1);           %(16a)
            iU =  ceil(100*log(1e4*hU*(exp(0.01)-1)+1)+1);           %(16b)

            iU = min(iU, 922);

            n = iU - iL + 1;

            h = zeros(n,1);

            m = (exp(0.02)-exp(0.01)) / (exp(iU/100.0)-exp(iL/100.0)) * ( hU - hL );

            if (iU == 922)
                m = 0.0001; % The ITU validation example seems to rely on this being the case
            end

            %(16c)
            for i = iL : iU

                h(i - iL + 1) = hL + m * (exp(0.01*(i-1)) - exp(0.01*(iL-1)))/(exp(0.01)-1);

            end

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %  Recommendation ITU-R P.676-13: Slant path geometry                     %
        %  Annex 1, §2.2.1, equation 17                                           %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function a = p676_slant_path_geometry17(obj, h, n, phi)
            %%p676_slant_path_geometry Computes a vector of path lengths
            %
            % Recommendation ITU-R P.676-14 §2.2.1 (17)
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % h           km       float    Vector of layer heights. Layer #i bounds are (h(i), h(i+1)),
            %                               so that the size of this vector is N+1, where N is the number of layers
            % n           km       float    Vector of refractive indices at the middle of each layer
            %                               at the height 0.5*(h(i+1) + h(i)) of size N
            % phi         deg      float    Local apparent elevation angle at height h(1)
            %
            % Outputs:
            % a           km       float    Vector of path lengths for each layer, of size N

            % Local zenith angle at or near the surface of the Earth
            % (complement of the apparent elevation angle)

            beta1 = 90 - phi;

            rE = 6371;

            r = rE + h(1:end-1);
            ri1 = rE + h(2:end);
            delta = ri1-r;

            beta  = asind(n(1)*r(1) ./(n.*r)  *sind(beta1));
            % alpha = asind(n(1)*r(1) ./(n.*ri1)*sind(beta1));

            a = -r.*cosd(beta) + sqrt(r.^2 .* (cosd(beta)).^2 + 2*r.*delta + delta.^2);

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment D to Annex 1                          %
        %                       Tropospheric scintillation                        %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function Ast = tropospheric_scintillation(obj, f, p, Nwet, theta, Ga)
            %% tropospheric_scintillation Computes the tropospheric scintillation attenuation
            %
            % Recommendation ITU-R P.619-5 Attachment D
            % Recommendation ITU-R P.618-12, Section 2.4.1 for scintillation intensity
            % Recommendation ITU-R P.453-14 for wet term of the surface refractivity
            %
            %
            % Inputs
            % Variable    Unit     Type     Description
            % f           GHz      float    Frequency (4 GHz <=f <= 20 GHz)
            % p           %        float    Time percentage (within the range 0 - 100)
            % Nwet        deg      float    Wet term of the surface refractivity exceeded
            % theta       deg      float    Free-space elevation angle (theta >= 5)
            % Ga          dBi      float    Earth-based antenna gain in the direction of the path
            %
            % Outputs:
            % Ast         dB       float    Tropospheric scintillation not exceeded for p percent time
            %                               Negative values for p < 50 indicate an enhancement in signal level


            if (f < 4 || f > 100)
                warning('This function is applicable for frequencies within the range 4 GHz to 100 GHz.');
                % The function computation continues with this warning
            end

            if (theta < 5)
                warning('This function is defined for free-space elevation angles larger than or equal to 5 degs.');
                Ast = 0;
                return;
            end

            % Use method given in § 2.4.1 of Recommendation ITU-R P.618-12
            % to calculate the scintillation intensity.

            % In this function it is assumed that the wet term of the surface
            % refractivity exceeded for the average year is obtained from
            % the digital maps in Recommendation ITU-R P.453 and therefore
            % it starts with Step 3

            %Nwet = get_interp2_Nwet_Annual_time_location(obj, p, phi_e, phi_n);

            % In this function, Nwet is an input parameter

            % Step 3: Calculate the standard deviation of the  reference signal amplitude

            sigma_ref = 3.6e-3 + 1e-4 * Nwet;                         %(43) P.618

            % Step 4: Calculate the effective path length using 1000 m for
            % the height of the turbulent layer hL

            hL = 1000;
            L = 2*hL ./ (sqrt( sind(theta).^2 + 2.35e-4 ) + sind(theta)); %(44) P.618

            % Step 5 is modified and follows Rec ITU-R P.619-5

            % The effective aperture of the earth-based antenna can be
            % estimated from its antenna gain in the direction of the path
            % using equation (48)

            Deff = 0.3 .* 10.^(0.05*Ga) ./ (pi*f);                    %(48)

            % Step 6: Calculate the antenna averaging factor

            x = 1.22 * Deff.^2 * f / L;                              %(46b)  P.618

            if (x >= 7)
                Ast = 0;
                return
            end

            g = sqrt(3.86 * (x.^2 + 1).^(11.0/12.0) * sin( 11.0/6.0 * atan(1.0/x) ) - 7.08 * x.^(5.0/6.0));   %(46a) P.618

            % Step 7: Calculate the standard deviation of the signal for
            % the applicable period and propagation path

            sigma = sigma_ref * f.^(7.0/12.0) * g / ( sind(theta).^(1.2) );          %(47) P.618

            if p <= 50

                logp = log10(p);

                ast = 2.672 - 1.258 * logp - 0.0835 * logp.^2 - 0.0597 * logp.^3;    %(49a)

                Ast = - sigma * ast;                                  %(50)

            else  % p > 50

                q = 100 - p;

                logq = log10(q);

                ast = 3.0 - 1.71 * logq + 0.072 * logq.^2 - 0.061 * logq.^3;         %(49b)

                Ast  = sigma * ast;                                   %(50)

            end

            return

        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment E to Annex 1                          %
        %           Beam clearance taking atmospheric refraction into account     %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function [Dc, Hr] = beam_clearance(obj, Ht, theta)
            %% beam_clearance Computes the ray height profile
            %
            % Recommendation ITU-R P.619-5 Attachment E
            %
            % Inputs
            % Variable    Unit     Type     Description
            % Ht          km       float    Altitude of earth-based station (above sea level)
            % theta       deg      float    Apparent elevation angle at the earth-based station
            %
            % Outputs:
            % Dc          km       float    Array of horizontal distances of the ray over the curved Earth
            % Hr          km       float    Array of ray altitudes at each horizontal distance Dc
            %
            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    20SEP24     Ivica Stevanovic, OFCOM         Initial version


            if (theta <= 5)

                % Initialize
                Nmax = 2000;
                Hr_tmp = zeros(Nmax);
                Dc_tmp = zeros(Nmax);

                Hr_tmp = [Ht];          % Ray altitude at the earth-based station (51)
                Dc_tmp = [0];           % Horizontal distance at the earth-based station (52)
                epsilon = theta * pi/180;    % Ray elevation angle above local horizontal (radians) (53)

                % Set the increment in horizontal distance over curved Earth

                delta_d = 1;                  %(54)

                Re = 6371.0;

                count = 2;

                while (1)
                    % Calculate the increment in ray elevation angle:

                    delta_eps = delta_d * (1.0/Re - 4.28715e-5 * exp(-Hr_tmp(count-1)/7.348));                %(55)

                    % Re-assign the ray height
                    Hr_tmp(count) = Hr_tmp(count - 1) + delta_d*epsilon;             %(56)

                    % Re-assign the ray elevation angle:
                    epsilon = epsilon + delta_eps;              %(57)

                    % Re-assign the horizontal distance over curved Earth
                    Dc_tmp(count) = Dc_tmp(count-1) + delta_d;           %(58)

                    count = count + 1;
                    if (count > Nmax)
                        break
                    end
                    if (Hr_tmp(count-1) >= 10)
                        break
                    end

                end

                Hr = Hr_tmp(1:count-1);
                Dc = Dc_tmp(1:count-1);
            else
                Re = 6371;
                Dcmax = sqrt(Re.^2 * tand(theta).^2 + 2 * Re * (10 - Ht) ) - Re*tand(theta);
                Dc = 0 : 1 : ceil(Dcmax);  % 1 km increments
                Hr = Ht + Dc.*tand(theta) + Dc.^2/(2*Re);
            end

            return
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %                        Attachment F to Annex 1                          %
        %     Test for whether precipitation-scatter calculation is necessary     %
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function pr_scatt = test_precipitation_scatter(obj, Pint, f, r1, r2, Ptx, G, dtx, drx, gamma_g, cyl, theta, theta_path, R_rain, pol)
            %% beam_clearance Computes the ray height profile
            %
            % Recommendation ITU-R P.619-5 Attachment F
            %
            % Inputs
            % Variable    Unit     Type     Description
            % Pint        dBW      float    Receiver's interference threshold
            % f           GHz      float    Frequency
            % r1,r2       m        float    Radii of the antenna beams (r1 <= r2)
            % Ptx         dBW      float    Total radiated power of the unwanted transmitter
            % G           dBi      float    Tx antenna gain in the direction of the common volume
            % dtx         km       float    Distance from the unwanted transmitter to the common volume represented by cylinders
            % drx         km       float    Distance of the interfered-with antenna from the common volume represented by cylinders
            % gamma_g     dB/km    float    Specific attenuation due to atmospheric gasses as given by Rec. ITU-R P.676
            % cyl         -        int      1/2 - Denotes which cylinder represent the unwanted beam
            % theta       deg      float    Scatter angle
            % theta_path  deg      float    Path inclination
            % R_rain      mm/h     float    Point rainfall rate for a 1 minute integration time exceeded for p% time
            % pol         -        int      Polarization 0 = horizontal, 1 = vertical, 2 = circular
            % Outputs:
            % pr_scatt    -        bool     If true, the full rain-scatter calculation should be conducted
            %
            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    18OCT24     Ivica Stevanovic, OFCOM         Initial version
            %
            % The test should not be used if the horizontal extent of the
            % common volume exceeds 6600*R_rain^-0.08 m (ITU-R P.619-6
            % Attachment F). That extent depends on the orientation of the
            % beams, which is not an input here, so the caller must check it.

            % Validity checks, ITU-R P.619-6 Attachment F
            if (r1 > r2)
                error('test_precipitation_scatter: r1 must not exceed r2 (r1 <= r2).');
            end
            if (theta <= 0 || theta >= 180)
                error('test_precipitation_scatter: the scatter angle theta must be between 0 and 180 degrees.');
            end
            if (theta < 10 || theta > 90)
                warning('test_precipitation_scatter: the test is considered reliable only for 10 <= theta <= 90 degrees.');
            end

            % Step 1: Calculate the cylinder lengths
            L1 = 2 * r2 / sind(theta);    % (60a)
            L2 = max(L1*cosd(theta), 2*r1*sind(theta));   %(60b)

            % Step 2: Calculate the power-flux density S in dBW incident
            % upon the circular end of the cylinder representing the
            % unwanted beam

            Peirp = Ptx + G;     %(61a)
            S = Peirp - 20*log10(dtx) - gamma_g*dtx - 71.0;     %(61)

            % Step 3: Calculate the power entering the illuminated end of
            % the cylinder representing the unwanted beam, according to
            % whether this is cylinder 1 or 2

            if cyl == 1
                Pin = S + 10*log10(pi*r1.^2);        %(62a)
            else
                Pin = S + 10*log10(pi*r2.^2);        %(62b)
            end

            % Step 4: Calculate the power leaving the other end of the
            % cylinder representing the unwanted beam

            % theta_path is in degrees; specific_rain_attenuation_p838
            % takes the path inclination in radians

            [gamma_r, ~] = specific_rain_attenuation_p838(obj, R_rain, f, theta_path*pi/180, pol);       %(63c)

            if cyl == 1
                Pout = Pin - 0.001 * gamma_r * L1;    %(63a)
            else
                Pout = Pin - 0.001 * gamma_r * L2;    %(63b)
            end

            % Step 5: Calculate the total power scattered from teh cylinder
            % representing the unwanted beam

            % Equation (64) rewritten as Pin + 10 log(1 - 10^(-0.1 (Pin - Pout)))
            % using expm1, so a small rain attenuation does not lose its
            % significant digits in the subtraction. With no attenuation
            % (Pin = Pout) Pscat = -Inf: no power is scattered.

            Pscat = Pin + 10*log10(-expm1(-0.1*log(10)*(Pin - Pout)));   %(64)

            % Step 6: Assuming that the rain scatter is isotropic,
            % calculate the scattered e.i.r.p. within the common volume

            if cyl == 1
                Peirps = Pscat;                                    %(65a)
            else
                Peirps = Pscat - 10*log10(r2.^2*L2/(r1.^2 *L1));   %(65b)
            end

            % Step 7: Calculate a vfactor to account for non-isotropic
            % scattering above 10 GHz

            Fnis = 0;

            if (f > 10)
                Fnis = 1e-3*R_rain.^0.4*cosd(theta)*(2*(f-10).^1.6 - 2.5*(f-10).^1.7);  %(66)
            end

            % Step 8: Estimate the unwanted scattered power received by teh
            % interfered-with antenna

            Ptxs = Peirps + Fnis - 20*log10(drx*f) - gamma_g*drx - 92.4;   %(67)

            pr_scatt = false;

            if (Pint - Ptxs < 20)

                pr_scatt = true;
            end

            return
        end

        function [gammaR, alpha] = specific_rain_attenuation_p838(obj, R, f, theta, pol )
            %p838 Recommendation ITU-R P.838-3
            %   This function computes the specific rain attenuation for
            %   a given rain rate, frequency, path inclination and polarization
            %   according to ITU-R Recommendation P.838-3
            %
            %     Input parameters:
            %     R        -   Rain rate (mm/h)
            %     f        -   Frequency (GHz): from 1 to 1000 GHz
            %     theta    -   Path inclination (radians)
            %     pol      -   Polarization 0 = horizontal, 1 = vertical, 2 = circular
            %
            %     Output parameters:
            %     gammaR -   specific rain attenuation (dB/km)
            %     alpha  -   exponent in the specific attenuation (-)

            if (f < 1 || f > 1000)
                warning('Frequency out of valid band [1, 1000] GHz.');
            end

            if pol == 0 % horizontal polarization

                tau = 0;

            elseif (pol == 1) % vertical polarization

                tau = pi/2;

            else % circular polarization

                tau = pi/4;

            end

            % Coefficients for kH
            Table1 = [  -5.33980 -0.10008 1.13098
                -0.35351 1.26970 0.45400
                -0.23789 0.86036 0.15354
                -0.94158 0.64552 0.16817];

            aj_kh = Table1(:,1);
            bj_kh = Table1(:,2);
            cj_kh = Table1(:,3);
            m_kh = -0.18961;
            c_kh = 0.71147;

            % Coefficients for kV

            Table2 = [  -3.80595 0.56934 0.81061
                -3.44965 -0.22911 0.51059
                -0.39902 0.73042 0.11899
                0.50167 1.07319 0.27195];

            aj_kv = Table2(:,1);
            bj_kv = Table2(:,2);
            cj_kv = Table2(:,3);
            m_kv = -0.16398;
            c_kv = 0.63297;

            % Coefficients for aH

            Table3 = [  -0.14318 1.82442 -0.55187
                0.29591 0.77564 0.19822
                0.32177 0.63773 0.13164
                -5.37610 -0.96230 1.47828
                16.1721 -3.29980 3.43990];

            aj_ah = Table3(:,1);
            bj_ah = Table3(:,2);
            cj_ah = Table3(:,3);
            m_ah  = 0.67849;
            c_ah  = -1.95537;

            % Coefficients for aV

            Table4 = [  -0.07771 2.33840 -0.76284
                0.56727 0.95545 0.54039
                -0.20238 1.14520 0.26809
                -48.2991 0.791669 0.116226
                48.5833 0.791459 0.116479];

            aj_av = Table4(:,1);
            bj_av = Table4(:,2);
            cj_av = Table4(:,3);
            m_av = -0.053739;
            c_av = 0.83433;

            logkh = sum(aj_kh.* exp(-((log10(f)-bj_kh)./cj_kh).^2)) + m_kh*log10(f) + c_kh;
            kh = 10.^(logkh);

            logkv = sum(aj_kv.* exp(-((log10(f)-bj_kv)./cj_kv).^2)) + m_kv*log10(f) + c_kv;
            kv = 10.^(logkv);

            ah = sum(aj_ah.* exp(-((log10(f)-bj_ah)./cj_ah).^2)) + m_ah*log10(f) + c_ah;

            av = sum(aj_av.* exp(-((log10(f)-bj_av)./cj_av).^2)) + m_av*log10(f) + c_av;

            k = (kh + kv + (kh - kv)*(cos(theta))^2 * cos(2*tau))/2;

            alpha = (kh*ah + kv*av + (kh*ah - kv*av)*(cos(theta))^2 * cos(2*tau))/(2*k);

            gammaR = k * R.^alpha;

        end

        function Nw = get_interp2_Nwet_Annual_time_location(obj, p, phie, phin)
            %% get_interp2_Nwet_Annual_time_location Interpolates the value from NWET_Annual at a given phie,phin,p
            %
            %     Recommenation iTU-R P.453-14, Section 2.2
            %
            %     Input parameters:
            %     p       -   Average year percentage (%) within the range 0.1% to 99%
            %     phie    -   Longitude, positive to east (deg) within the range -180 to 180
            %     phin    -   Latitude, positive to north (deg) within the range -90 to 90
            %
            %     Output parameters:
            %     Nw      -    Interpolated value for Nwet from the radiometeorological maps at point (phie,phin,p)
            %
            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    23AUG24     Ivica Stevanovic, OFCOM         Initial version

            if (p < 0.1 || p > 99)
                error('This function is defined for the average year time probabilities within the range 0.1% to 99%.');
            end

            % a) Determine two probabilities pabove and pbelow above and
            % below the desired probability from the following set

            p_set = [0.1 0.2 0.3 0.5 1 2 3 5 10 20 30 50 60 70 80 90 95 99];

            kk1 = find(p >= p_set);
            kk2 = find(p <= p_set);

            kbelow = kk1(end);
            kabove = kk2(1);

            if (kbelow == kabove)

                Nw = get_interp2_Nwet_Annual_location(obj, p, phie, phin);

            else

                % b) - c) determine wet term of the surface refractivity
                % Nwetabove and Nwetbelow at the probabilities pabove and
                % pbelow using 2D interpolation as described in
                % Recommendation ITU-R P.1144

                pabove = p_set(kabove);
                pbelow = p_set(kbelow);

                Nwetabove = get_interp2_Nwet_Annual_location(obj, pabove, phie, phin);
                Nwetbelow = get_interp2_Nwet_Annual_location(obj, pbelow, phie, phin);

                % d) determine the wet term of the surface refractivity
                % Nwet at the desired probability p interpolating Nwetabove
                % and Nwebelow vs pabove and pbelow to p on a linear Nwet
                % vs log(p) scale
                % Recommendation does not define the basis of log
                % Here we asume log10

                Nw = Nwetbelow + (Nwetabove - Nwetbelow)*(log10(p)-log10(pbelow))/(log10(pabove)-log10(pbelow));
            end

            return

        end


        function y = get_interp2_Nwet_Annual_location(obj, cs, phie, phin)
            %% get_interp2_Nwet_Annual_location Interpolates the value from NWET_Annual_cs at a given phie,phin
            %
            %     Input parameters:
            %     cs      -   float pointing to the radiometeorological map
            %                 allowed values of time percentages
            %                 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99
            %                 (rows-latitude: -90 to 90, columns-longitude: -180 to 180)
            %     phie    -   Longitude, positive to east (deg)
            %     phin    -   Latitude, positive to north (deg)
            %
            %     Output parameters:
            %     y      -    Interpolated value from the radiometeorological map at point (phie,phin)
            %                 as defined in Rec. ITU.R P.1144
            %
            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    23AUG24     Ivica Stevanovic, OFCOM         Initial version

            nr = 241;
            nc = 481;
            spacing = 0.75;

            if (phin < -90 || phin > 90)
                error ('Latitude must be within the range -90 to 90 degrees');
            end

            if (phie < -180 || phie > 180)
                error('Longitude must be within the range -180 to 180 degrees');
            end

            switch cs

                case 0.1
                    map = DigitalMaps_NWET_Annual_01();

                case 0.2
                    map = DigitalMaps_NWET_Annual_02();

                case 0.3
                    map = DigitalMaps_NWET_Annual_03();

                case 0.5
                    map = DigitalMaps_NWET_Annual_05();

                case 1
                    map = DigitalMaps_NWET_Annual_1();

                case 2
                    map = DigitalMaps_NWET_Annual_2();

                case 3
                    map = DigitalMaps_NWET_Annual_3();

                case 5
                    map = DigitalMaps_NWET_Annual_5();

                case 10
                    map = DigitalMaps_NWET_Annual_10();

                case 20
                    map = DigitalMaps_NWET_Annual_20();

                case 30
                    map = DigitalMaps_NWET_Annual_30();

                case 50
                    map = DigitalMaps_NWET_Annual_50();

                case 60
                    map = DigitalMaps_NWET_Annual_60();

                case 70
                    map = DigitalMaps_NWET_Annual_70();

                case 80
                    map = DigitalMaps_NWET_Annual_80();

                case 90
                    map = DigitalMaps_NWET_Annual_90();

                case 95
                    map = DigitalMaps_NWET_Annual_95();

                case 99
                    map = DigitalMaps_NWET_Annual_99();

            end

            latitudeOffset = phin + 90;
            longitudeOffset = phie + 180;

            latitudeIndex  = floor(latitudeOffset / spacing)  + 1;
            longitudeIndex = floor(longitudeOffset / spacing) + 1;

            latitudeFraction  = (latitudeOffset / spacing)  - (latitudeIndex  - 1);
            longitudeFraction = (longitudeOffset / spacing) - (longitudeIndex - 1);

            val_ul = map(latitudeIndex, longitudeIndex);
            val_ur = map(latitudeIndex, min(longitudeIndex + 1, nc));
            val_ll = map(min(latitudeIndex + 1, nr), longitudeIndex);
            val_lr = map(min(latitudeIndex + 1, nr), min(longitudeIndex + 1, nc));

            y1 = longitudeFraction  * ( val_ur - val_ul ) + val_ul;
            y2 = longitudeFraction  * ( val_lr - val_ll ) + val_ll;
            y  = latitudeFraction * ( y2 - y1 ) + y1;

            return
        end

        function Lces = cl_p2108_3(f, theta, p, h, hm)
            %cl_loss3 clutter loss according to P.2108-2 §3.3
            %   L = cl_p2108_3(f, theta, p, h, hm)
            %
            %   This function computes the statistical distribution of clutter loss
            %   as defined in ITU-R P.2108 (Section 3.3) for Earth to Space and Aeronautical
            %   paths
            %
            %     Input parameters:
            %     f       -   Frequency (GHz): 10 <= f <= 100
            %     theta   -   elevation angle (degrees):  0 <= th <= 90
            %     p       -   percentage of locations (%): 0 < p < 100
            %     h       -   ground station height (m): h >= 1
            %     hm      -   median clutter height (m): Low-rise: hm <= 8
            %                                            Mid-rise: 8 < hm <= 20
            %                                            High-rise: hm > 20
            %
            %     Output parameters:
            %     Lces     -   clutter loss according to P.2108 §3.3
            %
            %     Example:
            %     Lces = cl_p2108_3(f, theta, p, h, hm)

            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    12JUN25     Ivica Stevanovic, OFCOM         Initial version

            %% Read the input arguments and check them

            % Checking passed parameter to the defined limits

            if f < 0.5 || f > 100
                warning('cl_p2108_3: Frequency is outside of the valid domain [0.5, 100] GHz');
            end

            if theta < 0 || theta > 90
                warning('cl_p2108_3: Elevation angle is outside of the valid domain [0, 90] degrees');
            end


            if p <= 0 || p >= 100
                warning('cl_p2108_3: Percentage of locations is outside of the valid domain (0, 100) %%');
            end

            % Table 7: plos parameters for equations (7) and (8)
            if (hm <= 8)
                % Low-rise
                ak = 4.9;
                bk = 6.7;
                ck = 2.6;
                aC = 0.19;
                bC = 0;
                aV = 1.4;
                bV = 74;

            elseif (hm > 8 && hm <= 20)
                % Mid-rise
                ak = -2.6;
                bk =  6.6;
                ck =  2.0;
                aC =  0.42;
                bC = -6.7;
                aV =  0.15;
                bV =  97;

            else % hm > 20
                % High-rise
                ak =  2.4;
                bk =  7.0;
                ck =  1.0;
                aC =  0.19;
                bC = -2.7;
                aV =  0.15;
                bV =  98;
            end


            % Table 8: plos parameters for equations (9) and (10)
            if (hm <= 8)
                % Low-rise
                akp = 6.0;
                bkp = 0.07;
                aCp = 0.15;
                bC1p = 5.4;
                bC2p = -0.3;
                bC3p = 3.2;
                bC4p = 0.07;
                cCp = -27;
                aVp = 1.6;
                bVp = -17;

            elseif (hm > 8 && hm <= 20)
                % Mid-rise
                akp = 3.6;
                bkp = 0.05;
                aCp = 0.17;
                bC1p = 13;
                bC2p = -0.2;
                bC3p = 3.7;
                bC4p = 0.05;
                cCp = -41;
                aVp = 1;
                bVp = -21;

            else % hm > 20
                % High-rise
                akp = 5.0;
                bkp = 0.003;
                aCp = 0.17;
                bC1p = 32.6;
                bC2p = 0.012;
                bC3p = -23.9;
                bC4p = -0.07;
                cCp = -41;
                aVp = 1;
                bVp = -18;
            end

            % LoS probability (7-8)

            Vmax = min(aV*h + bV, 100);
            Ce = aC*h + bC;
            k = ((h + ak)/bk).^ck;
            pLoS = max(0, Vmax * ( ( 1 - exp( -k*(theta + Ce)/90 ) ) / (1 - exp(-k*(90 + Ce) / 90 ) ) ) );

            % Conditional probability of Fresnel zone clearance (9-10)

            Vmaxp = min(aVp*h + bVp, 0) * f.^(-0.55) + 100;
            Cep = (f*1e9).^aCp + bC1p * exp(bC2p * h) + bC3p * exp(bC4p * h) + cCp;
            kp = akp * exp (bkp * h);
            pFcLoS_LoS = max(0, Vmaxp * ( ( 1 - exp( -kp*(theta + Cep)/90 ) ) / (1 - exp(-kp*(90 + Cep) / 90 ) ) ) );

            % Probability of a link being Fresnel clear

            pFcLoS = pLoS * pFcLoS_LoS / 100;     %(11)

            if (p > pLoS)

                pp = (p - pLoS) / (100 - pLoS);  %(12a)

                % Table 9

                alpha1 = 8.54;
                alpha2 = 0.056;
                beta1 = 17.57;
                beta2 = 6.32;
                gamma1 = 0.63;
                gamma2 = 0.19;

                mu =    alpha1 + beta1 * log( 1 + ( 90 - theta) / 90 ) + f.^gamma1;   % (13a)
                sigma = alpha2 + beta2 * log( 1 + ( 90 - theta) / 90 ) + f.^gamma2;   % (13b)

                % Qinv(1-pp) = Finv(pp)
                Finv = sqrt(2) * erfinv(2*pp-1); % Using definition in P.1057

                Lces = max( mu + sigma*Finv, 6);


            elseif (p < pFcLoS)

                % Table 10

                theta1 = -3.542;
                theta2 = -155.1;
                sigma1 = -1.06;
                sigma2 = -6.342;

                Lces = theta1 * exp(theta2 * p / pFcLoS) + sigma1 * exp( sigma2 * p / pFcLoS);  %(15)

            else

                Lces = 6 * (p - pFcLoS) / (pLoS - pFcLoS);   % (14)

            end


            return
        end

        function L = bel_p2109(f, p, cl, th)
            %bel building entry loss according to ITU-R P.2109-1
            %   L = bel_p2109(f, p, cl, th)
            %
            %   This function computes the building entry loss not exceeded for the
            %   probability p as defined in ITU-R P.2109
            %
            %     Input parameters:
            %     f       -   Frequency (GHz): 0.08 <= f <= 100
            %     p       -   probability for which the loss is not exceeded (%): 0 < p < 100
            %     cl      -   building class (1 - 'traditional', 2 - 'thermally efficient')
            %     th      -   elevation angle at the building facade (degrees above the horizontal)
            %
            %     Output parameters:
            %     L       -   Building entry loss not exceeded for the probability p
            %
            %     Example:
            %     L = bel_p2109(f, p, cl, th)

            %     Rev   Date        Author                          Description
            %     -------------------------------------------------------------------------------
            %     v0    01MAY17     Ivica Stevanovic, OFCOM         Initial version

            %% Read the input arguments and check them

            % Checking passed parameters to the defined limits

            if f < 0.08 || f > 100
                warning('Frequency is outside the valid domain [0.08, 100] GHz');
            end

            if th < -90 || th > 90
                warning('Elevation angle is outside the valid domain [-90, 90] degrees');
            end


            if p <= 0 || p >= 100
                warning('Percentage of locations is outside the valid domain (0, 100) %%');
            end

            switch cl
                case 1
                    % traditional building
                    r = 12.64;
                    s = 3.72;
                    t = 0.96;
                    u = 9.6;
                    v = 2.0;
                    w = 9.1;
                    x = -3.0;
                    y = 4.5;
                    z = -2.0;

                case 2
                    % thermally efficient building
                    r = 28.19;
                    s = -3.00;
                    t = 8.48;
                    u = 13.5;
                    v = 3.8;
                    w = 27.8;
                    x = -2.9;
                    y = 9.4;
                    z = -2.1;

                otherwise
                    error('Wrong building class type.');
            end

            Le = 0.212 * abs(th);  % (10)
            Lh = r+s*log10(f)+t*(log10(f)).^2;  %(9)

            sigma2 = y + z*log10(f);  %(8)
            sigma1 = u + v*log10(f);  %(7)

            mu2 = w + x*log10(f);  %(6)
            mu1 = Lh + Le;  %(5)
            C = -3;  % (4)
            % TODO: remove norminv (from statistical toolbox) and replace
            % it by erfinv (using Rec. ITU-R P.1057)
            %B = norminv(p/100, mu2, sigma2);
            Finv = sqrt(2) * erfinv(2*p/100-1); % Using definition in P.1057
            A = mu1 + sigma1 * Finv;
            B = mu2 + sigma2 * Finv;

            L = 10*log10( 10^(0.1*A) + 10^(0.1*B) + 10^(0.1*C));

            return
        end

    end
end
