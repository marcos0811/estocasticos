% Trabajo Filtro de Wiener

%Lectura de la Imagen s(x,y)
s = imread('lena.jpg');

%Rgb to Gray
if size(s, 3) == 3
    s = rgb2gray(s);
end


s = im2double(s); % Convertimos los valores de la matriz a double para no saturar los calculos
[M, N] = size(s);
%% Efecto Blur
longitud = 30; % Cantidad de pixeles desplazados
angulo = 15; % Angulo del movimiento
% Respuesta al impulso del sistema h(x,y) (Point Spread Function)
h_psf = zeros(longitud, longitud);
fila_centro = floor(longitud/2) + 1;  % dibujamos linea en el centro de la matriz
h_psf(fila_centro, :) = 1;
h_psf = imrotate(h_psf, angulo, 'bilinear', 'crop');
h_psf = h_psf / sum(h_psf(:)); % h(x,y)
% Correccion de U posicion
H_temp = zeros(M, N); 
H_temp(1:longitud, 1:longitud) = h_psf; % Ponemos el filtro en la esquina
desplazamiento = -floor(longitud/2);
H_temp = circshift(H_temp, [desplazamiento, desplazamiento]);
h_psf = H_temp;

 

% Imagen blureada u(x,y)
S = fft2(s); %Pasamos la imagen al dominio de la frecuencia
H = fft2(h_psf); % Respuesta en frecuencia 
U = S.* H; % Convolucion en frecuencia 
u = real(ifft2(U)); % Regresamos al dominio del tiempo


figure('Name', 'Prueba de Degradación Determinista');
subplot(1,2,1); imshow(s); title('Original (s[x,y])');
subplot(1,2,2); imshow(u); title('Con Blur (u[x,y])');


%% Ruido Gaussiano Aditivo AWGN
varianza_ruido = 0.005;
media_ruido = 0;
% ruido = n
n = sqrt(varianza_ruido) * randn(size(u)) + media_ruido;

v = u + n;


figure('Name', 'Modelo de Degradación Completo');
subplot(1,3,1); imshow(s); title('Original (s)');
subplot(1,3,2); imshow(u); title('Blur (u)');
subplot(1,3,3); imshow(v); title('Blur + Ruido (v)');

% histograma del ruido
figure('Name', 'Análisis del Ruido');
histogram(n(:), 50); 
title(['Histograma del Ruido (Varianza = ' num2str(varianza_ruido) ')']);
ylabel('Frecuencia de píxeles'); xlabel('Valor del ruido');

%% Filtro de Wiener  
% G = H* Sss / |H|^2 * Sss + Snn
V = fft2(v);
H_conj = conj(H); %H*
H_mg2 = abs(H).^2; %|H|^2
%Aproximacion SNR de la relacion Snn / Sss = k aproximacion para recuperar la imagen 
k = 0.05;
% Modelo simplificado del filtro
Wiener = H_conj ./ (H_mg2 + k); 
%Aplicamos el filtro
S_aprox = Wiener .* V; 
s_aprox = real(ifft2(S_aprox));
%Error cuadratico medio MSE
error = s - s_aprox;
mse_val = sum(error(:).^2) / numel(s);
fprintf('Para K = %.4f, el MSE obtenido es: %.5f\n', k, mse_val);

figure('Name', 'Resultado del Filtro de Wiener');
subplot(1, 4, 1); imshow(s); title('Original (s)');
subplot(1, 4, 2); imshow(u); title('Blur (u)');
subplot(1, 4, 3); imshow(v); title('Dañada (v)');
subplot(1, 4, 4); imshow(s_aprox); title(['Restaurada']);


figure('Name', 'Mapa de Error Absoluto');

mapa_error = abs(s - s_aprox); 

imagesc(mapa_error); 
colormap jet; % rojo los errores altos y azul los bajos
colorbar; % Muestra la escala de valores
title('Mapa de Calor del Error');
axis off; % Oculta los ejes X/Y para limpieza


%%  MSE vs Ruido Barrido de los niveles de ruido 
fprintf('Iniciando análisis de sensibilidad...\n');

% Niveles de ruido
niveles_varianza = [0.0001, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05];
resultados_mse = zeros(1, length(niveles_varianza));

% Barrido de varianzas
for i = 1:length(niveles_varianza)
    var_temp = niveles_varianza(i);
    
    % Generamos ruido nuevo para esta iteración
    ruido_temp = sqrt(var_temp) * randn(M, N);
    v_temp = u + ruido_temp;
    
    % Pasamos a frecuencia
    V_temp = fft2(v_temp);
    
    % Aplicamos el filtro
    S_recup_temp = Wiener .* V_temp;
    s_temp = real(ifft2(S_recup_temp));
    
    % Calculamos y guardamos el MSE
    error_temp = s - s_temp;
    resultados_mse(i) = sum(error_temp(:).^2) / numel(s);
end

figure('Name', 'Análisis de Sensibilidad');
plot(niveles_varianza, resultados_mse, '-o', 'LineWidth', 2, 'MarkerFaceColor', 'r');
grid on;
title('Degradación de la Calidad vs. Potencia del Ruido');
xlabel('Potencia del Ruido (Varianza)');
ylabel('Error (MSE)');
legend(['Filtro con K = ' num2str(k)]);

fprintf('¡Análisis completado! Revisa las nuevas figuras.\n');

%% Comparación con Función Nativa de MATLAB (deconvwnr)

longitud = 30; 
angulo = 15; 

psf_nativo = zeros(longitud, longitud);
psf_nativo(floor(longitud/2)+1, :) = 1;
psf_nativo = imrotate(psf_nativo, angulo, 'bilinear', 'crop');
psf_nativo = psf_nativo / sum(psf_nativo(:));

% Aplicamos la el filtro de Wiener nativo 'deconvwnr'
%  deconvwnr(Imagen, PSF, NSR)
s_nativa = deconvwnr(v, psf_nativo, k);

% 3. Calculamos el MSE de la función nativa
error_nativa = s - s_nativa;
mse_nativa = sum(error_nativa(:).^2) / numel(s);

fprintf('------------------------------------------------\n');
fprintf('COMPARACIÓN DE RESULTADOS:\n');
fprintf('MSE Implementación : %.5f\n', mse_val);
fprintf('MSE Función deconvwnr: %.5f\n', mse_nativa);
fprintf('Diferencia entre métodos: %.8f\n', abs(mse_val - mse_nativa));
fprintf('------------------------------------------------\n');

% Visualización Comparativa Final
figure('Name', 'Comparación: Implementación vs Nativa');

subplot(1, 3, 1); 
imshow(s); 
title('Original');


subplot(1, 3, 2); 
imshow(s_aprox); 
title({'Filtro Implementado', ['MSE: ' num2str(mse_val, '%.4f')]});

subplot(1, 3, 3); 
imshow(s_nativa); 
title({'Función deconvwnr', ['MSE: ' num2str(mse_nativa, '%.4f')]});
