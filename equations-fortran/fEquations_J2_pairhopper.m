function output = fEquations_J2_pairhopper(x, eta, z02, z04, Eps, N, G)

% Gets the system size
M = length(eta);

% Extracts J1, J2 amplitudes from the flattened array
J1_amps = zeros(1,M);
matrix = zeros(M,M);
k = 1;
for i=2:M
    for j=1:i-1
        matrix(i,j) = x(k);
        matrix(j,i) = matrix(i,j);
        k = k+1;
    end
end
J2_amps = matrix;

% Computes the residuals
[~, output] = wrapper_J2_pairhopper([M, N], Eps, G, eta, ...
    z02, z04, J1_amps, J2_amps);
end