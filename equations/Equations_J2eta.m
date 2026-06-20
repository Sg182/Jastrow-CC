function F = Equations_J2eta(x, eps, N, G)

M = length(eps); 
eta = x(1:M);
F = zeros(1,M*(M+1)/2);

% Extracts the values of alpha2 and put it in a matrix
alpha1 = zeros(1,M);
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

% The energy:
AGP_norm = SumESF(eta.^2, N);
E = Energy(eta, eps, N, G, alpha1, alpha2);

% The diagonal elements:
% parfor k=1:M
%     F(k) = NpH(eta, eps, N, G, alpha1, alpha2, k) ...
%          + NpHDag(eta, eps, N, G, alpha1, alpha2, k) ...
%          - 2*E*Np(eta, N, k)/AGP_norm  ;
% end
parfor k=1:M
    F(k) = NpH(eta, eps, N, G, alpha1, alpha2, k) ...
         + HNp(eta, eps, N, G, alpha1, alpha2, k) ...
         - 2*E*Np(eta, N, k)/AGP_norm  ;
end

% The off-diagonal elements:
parfor k=1:1/2*M*(M-1)
    p = ceil(sqrt(2*(k)+.25)-.5) + 1;
    q = k - (p-2)*(p-1)/2;
    F(k+M) = NpNqH(eta, eps, N, G, alpha1, alpha2, [p,q])...
            -E*NpNq(eta, N, [p,q])/AGP_norm; 
end
end

