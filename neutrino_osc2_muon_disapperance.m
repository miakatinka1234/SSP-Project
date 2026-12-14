
%FLAVOUR:1=e, 2=mu, 3=tau
A = 2; %initial = mu
B = 2; %final = mu


theta12 = 0.5892;
theta23 = 0.7556;
theta13 = 0.1505;

m12= 7.537e-5;
m13 = 2.511e-3;
m32 = 2.436e-3;
%add error bars?

s12 = sin(theta12);
c12 = cos(theta12);
s23 = sin(theta23);
c23 = cos(theta23);
s13 = sin(theta13);
c13 = cos(theta13);
delta = pi;



R12 = [ c12,  s12,  0;
    -s12,  c12,  0;
    0,     0,  1 ];

R13 = [ c13,             0,  exp(-1i*delta)*s13;
    0,             1,                    0;
    -exp(1i*delta)*s13, 0,                 c13 ];

R23 = [ 1,    0,    0;
    0,  c23,  s23;
    0, -s23,  c23 ];


% Mass-squared differences in eV^2
%normal mass ordering


dm2 = [ 0,        0,        0;
    m12,   0,        0;
    m13, m32, 0
    ];


U = R23 * R13 * R12;

N = 5000;
L = 1000; %km (DUNE)
Emax = 0.2222; %Gev
LER = L/Emax;
LE = linspace(0, LER, N);
P = zeros(3,N);



dm2 = [ 0,        0,        0;
    m12,   0,        0;
    m13, m32, 0
    ];


% Values of the Dirac CP phase to compare
    delta_values = [0, pi/2];
P_delta = zeros(length(delta_values), N);
 for d = 1:length(delta_values)

    delta = delta_values(d);

    R12 = [ c12,  s12,  0;
        -s12,  c12,  0;
        0,     0,  1 ];

    R13 = [ c13,             0,  exp(-1i*delta)*s13;
        0,             1,                    0;
        -exp(1i*delta)*s13, 0,                 c13 ];

    R23 = [ 1,    0,    0;
        0,  c23,  s23;
        0, -s23,  c23 ];

    U = R23 * R13 * R12;

    for n = 1:N

        % Initial Kronecker-delta term
        P_delta(d,n) = double(A == B);

        % Sum over mass-eigenstate pairs i > j
        for k = 2:3
            for l = 1:k-1

                phase = 1.267 * dm2(k,l) * LE(n);

                J = conj(U(A,k)) * U(B,k) ...
                    * U(A,l) * conj(U(B,l));

                P_delta(d,n) = P_delta(d,n) ...
                    - 4 * real(J) * sin(phase)^2 ...
                    + 2 * imag(J) * sin(2*phase);
            end
        end
    end
end


%FLAVOUR:1=e, 2=mu, 3=tau
C = 2; %initial FLAVOUR: mu 
D = 1; %final flavour: electron



% Values of the Dirac CP phase to compare
delta_values =  [0, pi/2];
Q_delta = zeros(length(delta_values), N);

for d = 1:length(delta_values)

    delta = delta_values(d);

    R12 = [ c12,  s12,  0;
        -s12,  c12,  0;
        0,     0,  1 ];

    R13 = [ c13,             0,  exp(-1i*delta)*s13;
        0,             1,                    0;
        -exp(1i*delta)*s13, 0,                 c13 ];

    R23 = [ 1,    0,    0;
        0,  c23,  s23;
        0, -s23,  c23 ];

    U = R23 * R13 * R12;

    for n = 1:N

        % Initial Kronecker-delta term
        Q_delta(d,n) = double(C == D);

        % Sum over mass-eigenstate pairs i > j
        for k = 2:3
            for l = 1:k-1

                phase = 1.267 * dm2(k,l) * LE(n);

                J = conj(U(C,k)) * U(D,k) ...
                    * U(C,l) * conj(U(D,l));

                Q_delta(d,n) = Q_delta(d,n) ...
                    - 4 * real(J) * sin(phase)^2 ...
                    + 2 * imag(J) * sin(2*phase);
            end
        end
    end
end


% Plot nu_mu -> nu_e appearance probability
hold on
plot(LE, P_delta(1,:), 'r-', 'LineWidth', 1.2);
plot(LE, P_delta(2,:), 'r--', 'LineWidth', 1.2);
plot(LE, Q_delta(1,:), 'g-', 'LineWidth', 1.2);
plot(LE, Q_delta(2,:), 'g--', 'LineWidth', 1.2);
lgd = legend( '\mu, \delta_{CP} = 0', '\mu, \delta_{CP} = \pi/2', 'e, \delta_{CP} = 0', 'e, \delta_{CP} = \pi/2', 'Location', 'best', 'fontsize', 13);
lgd.Title.String = 'Final neutrino flavour';
xlabel('L/E (km/GeV)','FontSize',20);
ylabel('Probability','FontSize',18);

ylim([0 1]);

xlim([0, 4500]);
grid on;