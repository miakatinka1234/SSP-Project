

% FLAVOUR: 1=e, 2=mu, 3=tau
A = 2; % Initial flavour: muon
B = 1; % Final flavour: electron

% DUNE-like setup
N = 5000
L = 1000;                    % km;
E = logspace(-1, 1, N);% GeV


% Mixing angles

th12 = 0.5892;
th23 = 0.7556;
th13 = 0.1505;
% Mass-squared differences (eV^2)
m12= 7.537e-5;
m13 = 2.511e-3;
m32 = 2.436e-3;

s12 = sin(th12);
c12 = cos(th12);
s23 = sin(th23);
c23 = cos(th23);
s13 = sin(th13);
c13 = cos(th13);

% Mass-squared differences (eV^2)


dm2 = [0,    0,    0;
       m12,  0,    0;
       m13,  m32,  0];

% Fixed CP phase
delta = pi/2;

% Construct PMNS matrix for neutrinos
R12 = [c12, s12, 0;
      -s12, c12, 0;
         0,    0, 1];

R13 = [c13, 0, exp(-1i*delta)*s13;
          0, 1, 0;
      -exp(1i*delta)*s13, 0, c13];

R23 = [1, 0, 0;
       0, c23, s23;
       0, -s23, c23];

U = R23 * R13 * R12;

% Antineutrino PMNS matrix
Ubar = conj(U);

% Initialise probabilities
P_nu = zeros(1,N);
P_antinu = zeros(1,N);

for n = 1:N

    P_nu(n) = double(A == B);
    P_antinu(n) = double(A == B);

    for k = 2:3
        for l = 1:k-1

            phase = 1.267 * dm2(k,l) * L/E(n);

            % Neutrino probability
            J_nu = conj(U(A,k)) * U(B,k) ...
                 * U(A,l) * conj(U(B,l));

            P_nu(n) = P_nu(n) ...
                - 4*real(J_nu)*sin(phase)^2 ...
                + 2*imag(J_nu)*sin(2*phase);

            % Antineutrino probability
            J_anti = conj(Ubar(A,k)) * Ubar(B,k) ...
                   * Ubar(A,l) * conj(Ubar(B,l));

            P_antinu(n) = P_antinu(n) ...
                - 4*real(J_anti)*sin(phase)^2 ...
                + 2*imag(J_anti)*sin(2*phase);

        end
    end
end

% Plot comparison
figure;
hold on;

plot(E, P_nu, 'b-', 'LineWidth', 1.2);
plot(E, P_antinu, 'r-', 'LineWidth', 1.2);

set(gca, ...
    'XScale', 'log', ...
    'YScale', 'log', ...
    'FontSize', 15);

% Set tick positions
xticks([0.1 1 10]);
yticks([0.001, 0.01,0.1 1]);

% Optional: force decimal labels rather than scientific notation
xticklabels({'0.1', '1', '10'});
yticklabels({'0.001','0.01','0.1','1'});

% Match the requested axis ranges
xlim([0.1 10]);
ylim([0.001 1]);

xlabel('E_\nu (GeV)', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);

legend('$P(\nu_\mu \rightarrow \nu_e)$', ...
    '$P(\bar{\nu}_\mu \rightarrow \bar{\nu}_e)$', ...
    'Interpreter', 'latex', ...
    'Location', 'best', ...
    'FontSize', 22);

grid on;
hold off;