lc; clear; close all;

%% Parameters
N = 64;                     % Number of RIS elements
Pt_dBm = 0:5:30;            % AP transmit power range (dBm)
Pt = 10.^((Pt_dBm-30)/10);  % Convert dBm to Watts
Pc = 0.05;                  % Static circuit power (W)
Pris_per_element = 5e-3;    % RIS element power consumption (W)
Pris = N * Pris_per_element; % Total RIS power

BW = 1e6;                   % Bandwidth = 1 MHz
sigma2 = 1e-9;              % Noise power (W)

K_RIS_AP = 5;               % Rician factor AP→RIS
K_RIS_UE = 5;               % Rician factor RIS→UE

num_iter = 200;             % Monte Carlo trials for random phases

%% Results storage
EE_opt = zeros(size(Pt));
EE_rand = zeros(size(Pt));

%% Simulation
for p = 1:length(Pt)
    
    % ----- Channel generation -----
    % AP -> RIS (Rician fading)
    h_AP_RIS_LOS = ones(N,1); % normalized LOS component
    h_AP_RIS_NLOS = (randn(N,1)+1i*randn(N,1))/sqrt(2);
    h_AP_RIS = sqrt(K_RIS_AP/(K_RIS_AP+1))*h_AP_RIS_LOS + ...
               sqrt(1/(K_RIS_AP+1))*h_AP_RIS_NLOS;
    
    % RIS -> UE (Rician fading)
    h_RIS_UE_LOS = ones(N,1);
    h_RIS_UE_NLOS = (randn(N,1)+1i*randn(N,1))/sqrt(2);
    h_RIS_UE = sqrt(K_RIS_UE/(K_RIS_UE+1))*h_RIS_UE_LOS + ...
               sqrt(1/(K_RIS_UE+1))*h_RIS_UE_NLOS;
    
    % AP -> UE (Rayleigh fading)
    h_d = (randn+1i*randn)/sqrt(2);
    
    % ----- Optimal Phase Shifts -----
    theta_opt = -angle(h_AP_RIS .* h_RIS_UE);
    F_opt = sum(abs(h_AP_RIS).*abs(h_RIS_UE)); % coherent sum
    h_eff_opt = h_d + F_opt;
    
    R_opt = log2(1 + (Pt(p)*abs(h_eff_opt)^2)/sigma2); % bps/Hz
    EE_opt(p) = (BW * R_opt) / (Pt(p) + Pc + Pris);
    
    % ----- Random Phase Shifts -----
    R_temp = zeros(1,num_iter);
    for m = 1:num_iter
        theta_rand = 2*pi*rand(N,1);
        F_rand = sum(h_AP_RIS .* exp(1i*theta_rand) .* h_RIS_UE);
        h_eff_rand = h_d + F_rand;
        R_temp(m) = log2(1 + (Pt(p)*abs(h_eff_rand)^2)/sigma2);
    end
    R_rand = mean(R_temp);
    EE_rand(p) = (BW * R_rand) / (Pt(p) + Pc + Pris);
    
end

%% Plot
figure; hold on; grid on; box on;
plot(Pt_dBm, EE_opt, '-o', 'LineWidth', 1.8, 'MarkerSize', 7);
plot(Pt_dBm, EE_rand, '-s', 'LineWidth', 1.8, 'MarkerSize', 7);

xlabel('Transmit Power at AP (dBm)','FontSize',12,'FontWeight','bold');
ylabel('Energy Efficiency (bps/J)','FontSize',12,'FontWeight','bold');
legend('Optimal Phase Shifts','Random Phase Shifts','FontSize',11,'Location','best');
title('EE of STAR-RIS Aided System (Rician + Rayleigh Channels)');
set(gca,'FontSize',11,'LineWidth',1.2);