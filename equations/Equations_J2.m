function F = Equations_J2(x, eta, eps, N, G)

M = length(eta);  
F = zeros(1, M*(M-1)/2);

% Extracts the values of alpha_1,2 and assigns them to the variables 
% 'alpha1' and 'alpha2'.
alpha1 = zeros(1,M);
matrix = zeros(M,M);
k = 1;
for i=2:M
    for j=1:i-1
        matrix(i,j) = x(k);
        matrix(j,i) = x(k);
        k = k+1;
    end
end
alpha2 = matrix;

% The energy:
E = Energy(eta, eps, N, G, alpha1, alpha2);

% The off-diagonal elements:
parfor k=1:M*(M-1)/2
    p = ceil(sqrt(2*(k)+.25)-.5) + 1;
    q = k - (p-2)*(p-1)/2;
    F(k) = NpNqH(eta, eps, N, G, alpha1, alpha2, [p,q])-E*NpNq(eta, N, [p,q]); 
end
end

