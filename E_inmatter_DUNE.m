% Approximate constant-density matter probability:
% P(nu_mu -> nu_e) using a = G_F*N_e/sqrt(2).
%
% Flavour convention: 1=e, 2=mu, 3=tau
% L : baseline in km
% E : neutrino energy in GeV
% rho : matter density in g/cm^3
% Ye : electron fraction, approximately 0.5 in Earth matter
%
% Natural-unit conventions:
% G_F is in GeV^(-2), N_e is converted from cm^(-3) to GeV^3,
% and L is converted from km to GeV^(-1). Therefore a*L is dimensionless.

clear; clc;

% Oscillation parameters
th12 = 0.5892;
th23 = 0.7556;
th13 = 0.1505;

dm21 = 7.537e-5;       % eV^2
dm31 = 2.511e-3;       % eV^2, normal ordering

 delta_values = [ pi/2, 0, -pi/2,];

% DUNE-like setup
L = 1300;                    % km
rho = 2.85;                  % g/cm^3, average crust density
Ye = 0.50;                   % electrons per nucleon
E = logspace(-0.5, 1, 5000); % GeV


% Physical constants
GF = 1.1663787e-5;           % Fermi constant, GeV^(-2)
mu = 1.66053906660e-24;      % atomic mass unit, g
cm_to_GeVinv = 5.067730716e13; % 1 cm = ... GeV^(-1)
km_to_GeVinv = 1e5*cm_to_GeVinv;

% Electron number density in Earth matter:
% N_e = Ye * rho / mu, initially in cm^(-3)
Ne_cm3 = Ye * rho / mu;

% Convert N_e from cm^(-3) to GeV^3
Ne_GeV3 = Ne_cm3 / cm_to_GeVinv^3;

% Matter potential a = G_F*N_e/sqrt(2), in GeV
a_GeV = GF * Ne_GeV3 / sqrt(2);

% Baseline-dependent matter phase aL (dimensionless)
aL = a_GeV * L * km_to_GeVinv;


% Trigonometric factors
s12 = sin(th12); c12 = cos(th12);
s23 = sin(th23); c23 = cos(th23);
s13 = sin(th13); c13 = cos(th13)

% Oscillation phases
X31 = 1.267 * dm31 * L ./ E;
X21 = 1.267 * dm21 * L ./ E;

% Stable sin(x)/x helper
f31 = sinc_pi(X31 - aL);
fA  = sinc_pi(aL);




P_delta = zeros(length(delta_values), length(E));

for d = 1:length(delta_values)
    delta_CP = delta_values(d);

    term1 = s23^2 * sin(2*th13)^2 ...
        .* f31.^2 .* X31.^2;

    term2 = sin(2*th23) * sin(2*th13) * sin(2*th12) ...
        .* f31 .* X31 .* fA .* X21 ...
        .* cos(X31 + delta_CP);

    term3 = c23^2 * sin(2*th12)^2 ...
        .* fA.^2 .* X21.^2;

    P_delta(d,:) = term1 + term2 + term3;
end




% Plot on a logarithmic x-axis
figure;
hold on
semilogx(E, P_delta(1,:), 'g-', 'LineWidth', 1.5);
semilogx(E, P_delta(2,:), 'r-', 'LineWidth', 1.5);
semilogx(E, P_delta(3,:), 'b-', 'LineWidth', 1.5);
set(gca, 'XScale', 'log', 'fontsize', 14);
hold off;

xlabel('Neutrino energy E (GeV)','FontSize',18);
ylabel('P_{\nu_\mu \rightarrow \nu_e}','FontSize',19);
title('Electron Neutrino apperance probability in constant matter','FontSize',19);
legend('\delta_{CP} = +\pi/2', '\delta_{CP} = 0'...
    ,'\delta_{CP} = -\pi/2', 'Location','best','FontSize',17);

ylim([0 0.2]);
grid on



fprintf('N_e = %.4e cm^(-3)\n', Ne_cm3);
fprintf('a = %.4e GeV\n', a_GeV);
fprintf('a = %.4e eV\n', a_GeV*1e9);
fprintf('aL = %.4f for L = %.1f km\n', aL, L);



% Local helper: MATLAB sinc(x) means sin(pi*x)/(pi*x),
% so this function returns sin(x)/x instead.
function y = sinc_pi(x)
y = ones(size(x));
mask = abs(x) > 1e-12;
y(mask) = sin(x(mask)) ./ x(mask);
end
