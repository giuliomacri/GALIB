classdef Satellite
    % SATELLITE Configuration class for the Galilean satellites
    %
    %   Sat = Satellite.create('io')   % 'io', 'europa', 'ganymede', 'callisto'
    %
    % The SPICE kernels listed in Satellite.create are read from the folder
    % given by the environment variable TRIBITES_KERNELS, or from the
    % kernels/ folder next to this file if the variable is not set.

    properties
        Name                char
        NamePlanet          char
        NameSun             char
        EclipticEquator     char
        Observer            char
        FrameI              char = 'J2000'

        % Physical parameters
        h_2                 double = 0
        k_2                 double = 0
        MassKg              double
        RadiusKm            double

        MassPlanetKg        double
        RadiusPlanetKm      double
        MassSunKg           double
        RadiusSunKm         double

        StokesCnm           (:,:) double
        StokesSnm           (:,:) double

        InertiaTensorGravityKgKm2   double = zeros(3,3)

        % Orbital Parameters
        MeanMotionDegDay    double
        SemiMajorAxisKm     double
        Vartheta0           double
        resonance           double = 1

        % Ephemeris time span
        UtcStart            char = '2000 Jan 1 00:00:00';
        UtcEnd              char = '2050 Jan 1 00:00:00';

        % Frame Definitions
        BodyFrameDTM        char = '' % Body-fixed (cartographic) frame
        BodyFrameGravity    char = '' % Frame of the gravity field / inertia tensor

        % SPICE kernels
        Kernels             cell = {}

        % Initial Conditions [6x1]
        ICJ2000             double = NaN(6,1)
    end

    methods
        function obj = Satellite(name)

            cspice_kclear
            obj.Name = lower(name);

        end


        function loadKernels(obj)
            for k = 1:length(obj.Kernels)
                if exist(obj.Kernels{k}, 'file')
                    cspice_furnsh(obj.Kernels{k});
                else
                    fprintf('Warning: Kernel not found: %s\n', obj.Kernels{k});
                end
            end
        end

    end

    methods (Static)

        function obj = create(name)
            obj = Satellite(name);

            obj.NameSun = 'sun';

            % SPICE kernels (see README.md for where to download them)
            kernel_dir = getenv('TRIBITES_KERNELS');
            if isempty(kernel_dir)
                kernel_dir = fullfile(fileparts(mfilename('fullpath')), 'kernels');
            end
            generic_kernels = { ...
                fullfile(kernel_dir, 'naif0012.tls'), ...   % leap seconds
                fullfile(kernel_dir, 'pck00011.tpc'), ...   % IAU rotation models
                fullfile(kernel_dir, 'gm_de440.tpc'), ...   % GM values
                fullfile(kernel_dir, 'de440.bsp'), ...      % planets and Sun
                fullfile(kernel_dir, 'jup365.bsp')};        % Jupiter and its satellites

            switch lower(name)
                case 'io'
                    obj.NamePlanet = 'jupiter';
                    obj.Observer = 'jupiter';
                    obj.BodyFrameDTM     = 'IAU_IO';
                    obj.BodyFrameGravity = 'IAU_IO';
                    obj.EclipticEquator = 'IAU_JUPITER';
                    obj.Kernels = generic_kernels;
                    obj.MeanMotionDegDay = 203.4889583; obj.SemiMajorAxisKm = 421800;
                    % obj.ICJ2000 = [6.24780127603696; 0.444840745166943; 3.49100055424132; 3.02022400892992e-07; -7.73416958213913e-08; 0.147961467432743];
                    obj.Vartheta0 = 3.49100055424132; %obj.ICJ2000(3);

                    % Ephemeris time span
                    obj.UtcStart = '1600 JAN 09 23:59:18.816';
                    obj.UtcEnd   = '2200 JAN 09 23:58:50.816';

                case 'europa'
                    obj.NamePlanet = 'jupiter';
                    obj.Observer = 'jupiter';
                    obj.BodyFrameDTM     = 'IAU_EUROPA';
                    obj.BodyFrameGravity = 'IAU_EUROPA';
                    obj.EclipticEquator = 'IAU_JUPITER';
                    obj.Kernels = generic_kernels;
                    obj.MeanMotionDegDay = 101.3747242; obj.SemiMajorAxisKm = 671100;
                    %obj.ICJ2000 = [6.24907934785299; 0.436126936806042; 0.601438816734281; -1.18475042752289e-07; -1.17912131246349e-07; 0.0737155554156287];
                    obj.Vartheta0 = 0.601438816734281; %obj.ICJ2000(3);

                    % Ephemeris time span
                    obj.UtcStart = '1600 JAN 09 23:59:18.816';
                    obj.UtcEnd   = '2200 JAN 09 23:58:50.816';

                case 'ganymede'
                    obj.NamePlanet = 'jupiter';
                    obj.Observer = 'jupiter';
                    obj.BodyFrameDTM     = 'IAU_GANYMEDE';
                    obj.BodyFrameGravity = 'IAU_GANYMEDE';
                    obj.EclipticEquator = 'IAU_JUPITER';

                    % Ephemeris time span
                    obj.UtcStart = '1600 JAN 09 23:59:18.816';
                    obj.UtcEnd   = '2200 JAN 09 23:58:50.816';

                    obj.Kernels = generic_kernels;
                    obj.MeanMotionDegDay = 50.31760946360425; obj.SemiMajorAxisKm = 1070673.4539197974;

                    obj.ICJ2000 = [6.25836389807734; 0.447079688302767; 0.721281271055766; -2.78618243098042e-07; 8.13378958319212e-08; 0.0365922792116385];
                    obj.Vartheta0 = deg2rad(221.70392267033458 - 180);

                case 'callisto'
                    obj.NamePlanet = 'jupiter'; obj.Observer = 'jupiter';
                    obj.BodyFrameDTM     = 'IAU_CALLISTO';
                    obj.BodyFrameGravity = 'IAU_CALLISTO';
                    obj.EclipticEquator = 'IAU_JUPITER';
                    obj.Kernels = generic_kernels;
                    obj.MeanMotionDegDay = 21.5710728;
                    obj.SemiMajorAxisKm = 1882700;
                    %obj.ICJ2000 = [6.25098109300371; 0.443498597408505; 4.55306442855804; -5.46552748768051e-08; 3.14298831038568e-09; 0.0156869360565259];
                    obj.Vartheta0 = 4.55306442855804; %obj.ICJ2000(3);

                    % Ephemeris time span
                    obj.UtcStart = '1600 JAN 09 23:59:18.816';
                    obj.UtcEnd   = '2200 JAN 09 23:58:50.816';

                otherwise
                    error('Unknown satellite ''%s''. Use io, europa, ganymede or callisto.', name);
            end


            % Load the kernels
            obj.loadKernels();

            % Load gravity model
            [obj.MassKg, obj.RadiusKm, obj.StokesCnm, obj.StokesSnm, C_nd_estimate] = load_gravity_model(obj.Name, 'unnormalized');

            % Assign mass and radius of body 2 and body 3 (Jupiter and the Sun, units of kg and km)
            [obj.MassPlanetKg, obj.RadiusPlanetKm] = constants_ephemeris(obj.NamePlanet, 1, 1e3);
            [obj.MassSunKg, obj.RadiusSunKm] = constants_ephemeris(obj.NameSun, 1, 1e3);

            % Inertia tensor based on polar moment of inertia and degree 2 gravity coefficients
            [obj.InertiaTensorGravityKgKm2] = stokes2inertia(C_nd_estimate, obj.MassKg, obj.RadiusKm,  obj.StokesCnm, obj.StokesSnm);

        end
    end
end
