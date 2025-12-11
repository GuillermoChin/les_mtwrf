% EJEMPLOS DE USO PARA GENERATE_WIND_FIELD
% ---------------------------------------
% Este script muestra cómo definir campos de viento con condiciones
% iniciales personalizadas en 3D (estacionario) o 4D (dependiendo del
% tiempo) usando la función generate_wind_field.

%% 1) Campo estacionario: 0.5 m/s hacia el noroeste con fluctuaciones de ±0.1 m/s
x = 0:100:1000;   % m
z = 0:50:300;     % m
y = x;            % m
opts1.baseSpeed = 0.5;
opts1.azimuthDeg = 135;     % Noroeste (135° desde +X hacia +Y)
opts1.fluctStd  = [0.1 0.1 0.1];
opts1.randomSeed = 7;
windNW = generate_wind_field(x, y, z, opts1);

% Estadísticas rápidas
disp('Media del campo Noroeste (U,V,W):');
disp([mean(windNW.U(:)), mean(windNW.V(:)), mean(windNW.W(:))]);

%% 2) Campo no direccional inicial con fluctuaciones anisotrópicas que evoluciona en el tiempo
% Condición inicial: 0 m/s con fluctuaciones de 0.1 m/s en x,y y 0.01 m/s en z.
% Evolución temporal: aumento de 0.1 m/s por hora hasta 1 m/s a las 14 h,
% luego descenso de 0.1 m/s por hora hasta 0.01 m/s.
opts2.baseVector = [1 0 0]; % Dirección arbitraria que luego se reescala
opts2.fluctStd   = [0.1 0.1 0.01];
opts2.time       = 6:1:20;  % horas locales
opts2.speedSchedule = [ ...
    6   0.0;  % 6:00  -> 0   m/s
    14  1.0;  % 14:00 -> 1.0 m/s
    18  0.01];% 18:00 -> 0.01 m/s
opts2.minSpeed = 0.01;
opts2.maxSpeed = 1.0;
opts2.randomSeed = 21;
windTime = generate_wind_field(x, y, z, opts2);

% Evolución horaria del módulo medio en U, V y W
meanU = squeeze(mean(windTime.U, [1 2 3]));
meanV = squeeze(mean(windTime.V, [1 2 3]));
meanW = squeeze(mean(windTime.W, [1 2 3]));

figure;
plot(opts2.time, meanU, 'r-o', opts2.time, meanV, 'b-s', opts2.time, meanW, 'k-d');
xlabel('Hora local'); ylabel('Velocidad media (m/s)');
legend({'U','V','W'}); grid on;
title('Evolución temporal del campo de viento sintético');
