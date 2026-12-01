% ====== PROPIEDADES DE LOS MEDIOS ======
% Medio 1 (Superior)
vp1  = 6.0;   % Velocidad P (km/s)
vs1  = 2.3;   % Velocidad S (km/s)
rho1 = 2.5;   % Densidad (g/cm^3)

% Medio 2 (Inferior)
vp2  = 5.5;   % Velocidad P (km/s) - Modificada para ver ángulo crítico claro
vs2  = 3.2;   % Velocidad S (km/s)
rho2 = 2.8;   % Densidad (g/cm^3)

% ====== VECTOR DE ÁNGULOS DE INCIDENCIA ======
angulos_deg = 0:0.1:90; % De 0 a 90 grados con paso de 0.1
N = length(angulos_deg);

% Pre-asignar espacio para los resultados (mejora la velocidad en MATLAB)
R_PP = zeros(1, N);
R_PS = zeros(1, N);
T_PP = zeros(1, N);
T_PS = zeros(1, N);

% ====== BUCLE PARA RESOLVER EL SITEMA EN CADA ÁNGULO ======
for i = 1:N
    alpha1 = deg2rad(angulos_deg(i));
    
    % Parámetro del rayo (Ley de Snell)
    p = sin(alpha1) / vp1;
    
    % Cálculo de ángulos resultantes (pueden ser complejos)
    alpha2 = Library_asin(p * vp2); % P transmitida
    beta1  = Library_asin(p * vs1); % S reflejada
    beta2  = Library_asin(p * vs2); % S transmitida
    
    % Cosenos útiles
    ca1 = cos(alpha1); ca2 = cos(alpha2);
    cb1 = cos(beta1);  cb2 = cos(beta2);
    
    % Matriz de continuidad (4x4) - Formulación Aki & Richards
    A = [
        -sin(alpha1),  -cos(beta1),   sin(alpha2),   -cos(beta2);
         cos(alpha1),  -sin(beta1),   cos(alpha2),    sin(beta2);
         rho1*vp1*cos(2*beta1),          -rho1*vs1*sin(2*beta1),          rho2*vp2*cos(2*beta2),           rho2*vs2*sin(2*beta2);
         rho1*(vs1^2/vp1)*sin(2*alpha1),  rho1*vs1*cos(2*beta1),           rho2*(vs2^2/vp2)*sin(2*alpha2), -rho2*vs2*cos(2*beta2)
    ];

    % Vector de la onda P incidente (4x1)
    b = [
         sin(alpha1);
         cos(alpha1);
        -rho1*vp1*cos(2*beta1);
         rho1*(vs1^2/vp1)*sin(2*alpha1)
    ];

    % Resolver el sistema de ecuaciones usando el operador backslash \
    x = A \ b;
    
    % Guardar el módulo absoluto (Magnitud de la amplitud)
    R_PP(i) = abs(x(1));
    R_PS(i) = abs(x(2));
    T_PP(i) = abs(x(3));
    T_PS(i) = abs(x(4));
end

% ====== ÁNGULO CRÍTICO TEÓRICO ======
if vp2 > vp1
    angulo_critico = rad2deg(asin(vp1/vp2));
end

% ====== CONFIGURACIÓN DE LA GRÁFICA ======
figure('Position', [100, 100, 850, 500]); % Ajusta tamaño de la ventana

% Graficar las curvas
plot(angulos_deg, R_PP, 'b-', 'LineWidth', 2); hold on;
plot(angulos_deg, R_PS, 'b--', 'LineWidth', 1.5);
plot(angulos_deg, T_PP, 'r-', 'LineWidth', 2);
plot(angulos_deg, T_PS, 'r--', 'LineWidth', 1.5);

% Dibujar línea vertical en el ángulo crítico si existe
if vp2 > vp1
    xline(angulo_critico, 'k:', 'LineWidth', 1.5, 'Label', sprintf('Ángulo Crítico (%.1f°)', angulo_critico));
end

% Detalles estéticos de la gráfica
title('Coeficientes de Amplitud de Reflexión y Transmisión (Onda P Incidente)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Ángulo de Incidencia \theta_{P1} (grados)', 'FontSize', 11);
ylabel('Módulo del Coeficiente de Amplitud', 'FontSize', 11);
grid on;
xlim([0, 90]);
ylim([0, max([R_PP, R_PS, T_PP, T_PS]) + 0.1]);

% Leyenda
legend('P Reflejada (R_{PP})', 'S Reflejada (R_{PS})', 'P Transmitida (T_{PP})', 'S Transmitida (T_{PS})', 'Location', 'best');

% Función auxiliar para evitar errores de dominio con asin en MATLAB
function angle = Library_asin(val)
    if abs(val) > 1
        % Si supera 1, calculamos el componente complejo manualmente o dejamos que MATLAB lo haga
        angle = asin(complex(val));
    else
        angle = asin(val);
    end
end
