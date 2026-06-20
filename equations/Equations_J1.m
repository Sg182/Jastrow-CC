function F = Equations_J1(x, eta, eps, N, G)

M = length(eta);  
F = zeros(1, M);

% Extracts the values of alpha_1. Sets all alpha2 to zero.
alpha1 = x;
alpha2 = zeros(M,M);

% The energy:
E = Energy(eta, eps, N, G, alpha1, alpha2);

% The diagonal elements:
parfor k=1:M
    F(k) = NpH(eta, eps, N, G, alpha1, alpha2, k) - E*Np(eta, N, k);
end
end

