function love_radians_with_intersections()
    
    clear; clc; close all;

    %% 1. Model params
    H = 2.0;          % Thickness (km)
    beta1 = 2.0;      % S-Velocity medium 1 (km/s)
    rho1 = 2.2;       % Density medium 1
    mu1 = rho1 * beta1^2; %share modulus
    
    beta2 = 3.5;      % Velocity medium 2 (km/s)
    rho2 = 2.7;       % Density medium 2
    mu2 = rho2 * beta2^2; %share modulus

    %% 2. Frequency
    f = 2;          
    omega = 2 * pi * f;

    %% 3. Max Theta values, C = beta2
    % beta1 < C < beta2
    theta_max = omega * H * sqrt(1/beta1^2 - 1/beta2^2);
    
    % Theta range values
    theta_vec = linspace(0.001, theta_max - 0.001, 2000);
    %C as a function of omega
    inv_c2_vec = 1/beta1^2 - (theta_vec ./ (omega * H)).^2;
    c_vec = 1 ./ sqrt(inv_c2_vec);

    % considere that shear wave interference is equals to
    % the boundary conditions
    % tan ( w mu1 H ) = mu2 mu2_medium^ / mu1 mu1_medium^
    %     SWI         =       BONDARY
    %Shear wave interfernce
    SWI = tan(theta_vec);
    % Boundary-condition curve
    BONDARY = (mu2 * sqrt(1./c_vec.^2 - 1/beta2^2)) ./ ...
        (mu1 * sqrt(1/beta1^2 - 1./c_vec.^2));
    
    % Max. values for the asymptote
    SWI(abs(SWI) > 50) = NaN; 

    %% 4. Graph the results 

    f1=figure('Color', 'w', 'Position', [200, 200, 850, 550]);

    plot(theta_vec, SWI, 'b-', 'LineWidth', 2.0, 'DisplayName', ' [tan(\omega \mu_\beta1 H)]'); 
    hold on;
    plot(theta_vec, BONDARY, 'r--', 'LineWidth', 2.5, 'DisplayName', ' [Boundary constrain]'); 

    % Anonymus function used to find the values of theta
    % where SWI and BOUNDARY = 0 
    dispersion_eq_theta = @(th) tan(th) - ...
        (mu2 * sqrt((1/beta1^2 - (th/(omega*H)).^2) - 1/beta2^2)) ./ ...
        (mu1 * th / (omega * H));
    
    % Getting the numer of overtones
    num_max_modos = floor(theta_max / pi);
    if mod(theta_max, pi) > pi/2; num_max_modos = num_max_modos + 1; end
    fprintf('Number of overtones: %.0f\n',num_max_modos);
    
    for m = 0:num_max_modos
        % limits to avoid inf 
        theta_start = max(1e-4, m * pi + 1e-4);
        theta_end   = min(theta_max - 1e-4, (m + 0.5) * pi - 1e-4);
        
        if theta_start >= theta_end; continue; end
        
        options = optimset('Display', 'off');
        [theta_match, ~, exitflag] = fzero(dispersion_eq_theta, [theta_start, theta_end], options);
        
        %plotting the values where SWI and BOUNDARY intercept
        if exitflag > 0
            % getting the velocity for tha value
            c_match = 1 / sqrt(1/beta1^2 - (theta_match / (omega * H))^2);
            y_match = tan(theta_match);

            plot(theta_match, y_match, 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g', ...
                 'HandleVisibility', 'off');

            if m == 0
                mode_name = 'Fundamental Mode';
            else
                mode_name = ['Over Tone ' num2str(m)];
            end

            text_str = sprintf('%s\n\\theta = %.3f rad\nc = %.3f km/s', ...
                               mode_name, theta_match, c_match);
            text(theta_match + 0.05, y_match, text_str, 'FontSize', 9, 'FontWeight', 'bold');

            fprintf('%s\n\\theta = %.4f rad, c = %.4f km/s\n', ...
                    mode_name, theta_match, c_match);
        end
    end

    %% 6. Asymptote ref. lines (\pi/2, 3\pi/2, ...)
    current_asymptote = pi/2;
    while current_asymptote < theta_max
        xline(current_asymptote, 'k:', 'LineWidth', 1.1, 'HandleVisibility', 'off');
        text(current_asymptote - 0.15, -4, [ label_frac_pi(current_asymptote)], ...
             'Rotation', 90, 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
        current_asymptote = current_asymptote + pi;
    end

    %% 7. Adjust final format
    grid on;
    ylim([-5, 50]);
    xlim([0, theta_max + 0.2]);
    xlabel('\omega H \cdot \surd(1/\beta_1^2 - 1/c^2) (Radians)', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Amplitude', 'FontSize', 12, 'FontWeight', 'bold');
    title(['Surface Wave dispersion (f = ' num2str(f) ' Hz)'], 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location', 'northwest');
    saveas(f1, "surface_wave_eq.png");

end

function str = label_frac_pi(val)
    % aux. function 
    if abs(val - pi/2) < 1e-3, str = '\pi/2';
    elseif abs(val - 3*pi/2) < 1e-3, str = '3\pi/2';
    else, str = [num2str(val/pi, '%.1f') '\pi'];
    end
end
