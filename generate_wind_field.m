function wind = generate_wind_field(x, y, z, options)
%GENERATE_WIND_FIELD Crea un campo de viento sintético en 3D o 4D.
%   wind = GENERATE_WIND_FIELD(x, y, z, options) genera las componentes U,
%   V y W del viento en los puntos definidos por los vectores x, y y z. El
%   resultado puede ser tridimensional (sin variación temporal) o
%   cuatridimensional si se proporciona un vector de tiempo en options.time.
%
%   Entradas
%   --------
%   x, y, z        : Vectores con las coordenadas de cada eje (m o km).
%   options.baseSpeed      : Intensidad media del viento (m/s). Default: 0.
%   options.azimuthDeg     : Dirección azimutal en grados medida desde +X
%                            hacia +Y (0 = Este, 90 = Norte). Default: 0.
%   options.elevationDeg   : Ángulo de elevación en grados (0 = horizontal,
%                            90 = hacia +Z). Default: 0.
%   options.baseVector     : Vector [Ux Uy Uz] opcional para fijar la
%                            dirección directamente (se normaliza). Si se
%                            proporciona, sobreescribe azimuth/elevation.
%   options.fluctStd       : Desviación estándar de las fluctuaciones
%                            aleatorias [sigUx sigUy sigUz]. Default: [0 0 0].
%   options.time           : Vector de tiempo (por ejemplo en horas). Si se
%                            deja vacío, el campo es estacionario.
%   options.speedSchedule  : Matriz Nx2 con pares [tiempo, velocidad] para
%                            interpolar la evolución temporal del módulo.
%   options.speedFunction  : Función handle @(t) que devuelve la velocidad
%                            media a cada instante t (tiene precedencia sobre
%                            speedSchedule).
%   options.minSpeed       : Límite inferior del módulo del viento. Default: 0.
%   options.maxSpeed       : Límite superior del módulo del viento. Default: Inf.
%   options.randomSeed     : Semilla opcional para reproducibilidad.
%
%   Salida
%   ------
%   wind.U, wind.V, wind.W : Arreglos del tamaño [numel(x) numel(y) numel(z)]
%                            o [numel(x) numel(y) numel(z) numel(time)].
%   wind.x, wind.y, wind.z : Copia de las coordenadas usadas.
%   wind.time              : Vector temporal (vacío si es estacionario).
%
%   Ejemplo rápido
%   --------------
%   x = 0:100:500; y = 0:100:500; z = 0:50:200;
%   opts.baseSpeed = 0.5; opts.azimuthDeg = 135; % Noroeste
%   opts.fluctStd = [0.1 0.1 0.05];
%   campo = generate_wind_field(x, y, z, opts);
%   mean(campo.U, [1 2 3]) % ~-0.35 m/s en x
%
%   Nota: Para reproducir trayectorias temporales, defina options.time y un
%   perfil de velocidad mediante speedFunction o speedSchedule.

arguments
    x (1,:) double
    y (1,:) double
    z (1,:) double
    options.baseSpeed (1,1) double {mustBeNonnegative} = 0
    options.azimuthDeg (1,1) double = 0
    options.elevationDeg (1,1) double = 0
    options.baseVector (1,3) double = [NaN NaN NaN]
    options.fluctStd (1,3) double {mustBeNonnegative} = [0 0 0]
    options.time (1,:) double = []
    options.speedSchedule double = []
    options.speedFunction = []
    options.minSpeed (1,1) double {mustBeNonnegative} = 0
    options.maxSpeed (1,1) double {mustBeNonnegative} = Inf
    options.randomSeed double = []
end

if ~isempty(options.randomSeed)
    rng(options.randomSeed);
end

nt = numel(options.time);
useTime = nt > 0;

[X, Y, Z] = ndgrid(x, y, z); %#ok<NASGU>
gridSize = [numel(x), numel(y), numel(z)];

if any(~isnan(options.baseVector))
    baseDir = options.baseVector / max(norm(options.baseVector), eps);
    baseSpeed = norm(options.baseVector);
    if options.baseSpeed > 0
        baseSpeed = options.baseSpeed; % Permite redimensionar el módulo
    end
else
    az = deg2rad(options.azimuthDeg);
    el = deg2rad(options.elevationDeg);
    baseDir = [cos(el) * cos(az), cos(el) * sin(az), sin(el)];
    baseSpeed = options.baseSpeed;
end

if ~useTime
    U = baseDir(1) * baseSpeed + options.fluctStd(1) * randn(gridSize);
    V = baseDir(2) * baseSpeed + options.fluctStd(2) * randn(gridSize);
    W = baseDir(3) * baseSpeed + options.fluctStd(3) * randn(gridSize);
else
    U = zeros([gridSize, nt]);
    V = zeros([gridSize, nt]);
    W = zeros([gridSize, nt]);
    for k = 1:nt
        t = options.time(k);
        meanSpeed = temporal_speed(baseSpeed, t, options);
        meanSpeed = min(max(meanSpeed, options.minSpeed), options.maxSpeed);
        U(:,:,:,k) = baseDir(1) * meanSpeed + options.fluctStd(1) * randn(gridSize);
        V(:,:,:,k) = baseDir(2) * meanSpeed + options.fluctStd(2) * randn(gridSize);
        W(:,:,:,k) = baseDir(3) * meanSpeed + options.fluctStd(3) * randn(gridSize);
    end
end

wind = struct( ...
    'U', U, ...
    'V', V, ...
    'W', W, ...
    'x', x, ...
    'y', y, ...
    'z', z, ...
    'time', options.time);
end

function speed = temporal_speed(baseSpeed, t, options)
%TEMPORAL_SPEED Obtiene la velocidad media en el instante t.
    if ~isempty(options.speedFunction)
        speed = options.speedFunction(t);
    elseif ~isempty(options.speedSchedule)
        schedule = options.speedSchedule;
        if size(schedule, 2) ~= 2
            error('speedSchedule debe tener dos columnas: [tiempo, velocidad].');
        end
        speed = interp1(schedule(:,1), schedule(:,2), t, 'linear', 'extrap');
    else
        speed = baseSpeed;
    end
end
