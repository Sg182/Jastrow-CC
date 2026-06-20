function output = fEquations_J1(x, eta, z02, z04, Eps, N, G)

% Gets the system size
M = length(eta);

% Extracts J1, J2 amplitudes from the flattened array
J2_amps = zeros(M,M);

% Computes the residuals
[~, output] = wrapper_J1([M, N], Eps, G, eta, z02, z04, x, J2_amps);
end