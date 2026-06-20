function F = Equations(x, eta, eps, N, G)

M = length(eta);  
F = zeros(1, M +1/2*M*(M-1));

% Extracts the values of alpha_1,2 and assigns them to the variables 
% 'alpha1' and 'alpha2'.
alpha1 = x(1:M);
matrix = zeros(M,M);
k = M+1;
for i=2:M
    for j=1:i-1
        matrix(i,j) = x(k);
        matrix(j,i) = matrix(i,j);
        k = k+1;
    end
end
alpha2 = matrix;
%[alpha1, alpha2] = makeAlpha(x, M);

% The energy:
E = Energy(eta, eps, N, G, alpha1, alpha2);

% The diagonal elements:
parfor k=1:M
    F(k) = NpH(eta, eps, N, G, alpha1, alpha2, k)-E*Np(eta, N, k);
end

% The off-diagonal elements:
parfor k=1:1/2*M*(M-1)
    p = ceil(sqrt(2*(k)+.25)-.5) + 1;
    q = k - (p-2)*(p-1)/2;
    F(k+M) = NpNqH(eta, eps, N, G, alpha1, alpha2, [p,q])-E*NpNq(eta, N, [p,q]); 
end
end

