
%initial FLAVOUR:1=e, 2=mu, 3=tau
A = 2; %electron

theta12 = 0.5892;
theta23 = 0.7556;
theta13 = 0.1505;

m12= 7.537e-5;
m13 = 2.511e-3;
m32 = 2.436e-3;


s12 = sin(theta12);
c12 = cos(theta12);
s23 = sin(theta23);
c23 = cos(theta23);
s13 = sin(theta13);
c13 = cos(theta13);
delta = 0;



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


for B = 1:3 %final flavour
    for n = 1:N

        % Kronecker delta: 1 if A=B, otherwise 0
        P(B,n) = (A == B);

       %loop over mass eigenstate pairs

       for k = 2:3
            for l = 1:k-1

                phase = 1.267*dm2(k,l)*LE(n);

                J = conj(U(A,k))*U(B,k) ...
                    * U(A,l)*conj(U(B,l));

                P(B,n) = P(B,n) ...
                    - 4*real(J)*sin(phase)^2 ...
                    + 2*imag(J)*sin(2*phase);
            end
        end
    end
end


plot(LE, P(1,:), 'g', ...
    LE, P(2,:), 'r', ...
    LE, P(3,:), 'b', ...
    'LineWidth', 1.2);

lgd = legend('e', '\mu', '\tau','FontSize',15);
lgd.Title.String = 'Final neutrino flavour';
xlabel('L/E (km/GeV)' ,'FontSize',17);
ylabel('Probability','FontSize',17);
ylim([0 1]);
xlim([0, 4500]);
set(gca, 'FontSize', 15);
grid on;




