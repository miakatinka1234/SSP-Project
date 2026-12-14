clear

% Oscillation parameters

theta12 = 0.5892;
theta23 = 0.7556;
theta13 = 0.1505;

dm21 = 7.537e-5;       % eV^2
dm31 = 2.511e-3;      % eV^2, normal ordering


% Trigonometric factors
s12 = sin(th12); c12 = cos(th12);
s23 = sin(th23); c23 = cos(th23);
s13 = sin(th13); c13 = cos(th13)

alpha = dm21/dm31;





% DUNE-like setup
L = 1300;                    % km
rho = 2.85;                  % g/cm^3, average crust density
Ye = 0.50;                   % electrons per nucleon
E = logspace(-0.5, 1, 5000); % GeV

% Oscillation phase
X31 = 1.267 * dm31 * L ./ E;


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


% Dimensionless matter parameter
Ahat = a_GeV / dm31;


% Jarlskog combination
JCP = s12*c12*s23*c23*s13*c13^2;


delta_values = [pi/2, 0, -pi/2, ];

P_delta = zeros(length(delta_values), length(E));

for d = 1:length(delta_values)

    delta_CP = delta_values(d);

    term1 = 1 ...
        - 4*c13^2*s23^2*(1-c13^2*s23^2) ...
        .* sin(X31).^2;

    term2 = 4*alpha*( ...
        c12^2*c23^2*s23^2 .* sin(X31).^2 ...
        - JCP*c23*cos(X31 + delta_CP) ...
        .* (sin(Ahat.*X31)./Ahat) ...
        .* sin(X31) ...
        );

    P_delta(d,:) = term1 + term2;

end


figure;
hold on;

ylim([0,1]);

semilogx(E, P_delta(1,:), 'g-', 'LineWidth', 1.5);
semilogx(E, P_delta(2,:), 'r-', 'LineWidth', 1.5);
semilogx(E, P_delta(3,:), 'b-', 'LineWidth', 1.5);
set(gca, 'XScale', 'log', 'fontsize', 15);
xlim([10^-0.5, 10]);

xlabel('E_\nu (GeV)','FontSize',18);
ylabel('P(\nu_\mu \rightarrow \nu_\mu)','FontSize',20);

title('Muon Neutrino Survival Probability in constant Matter','FontSize',18);

legend('\delta_{CP}=+\pi/2', ...
    '\delta_{CP}=0', ...
    '\delta_{CP}=-\pi/2', ...
    'Location','best','FontSize',18);


grid on;
box on;
hold off;