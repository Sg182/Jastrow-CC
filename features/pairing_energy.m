function Energy = pairing_energy(eta, N, epsilon, G)

% Useful variables
M = length(eta);
Energy = 0;
gems = eta.^2;

% 1-body part
for p=1:M
    Energy = Energy + 2*epsilon(p)*(eta(p)^2)*SumESF(gems, N-1, p);
end

% 2-body part
for p=1:M
    for q=1:M
        Energy = Energy - G*(eta(p)*eta(q))*SumESF(gems, N-1, [p,q]);
    end
end
end

