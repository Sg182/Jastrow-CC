function [alpha1, alpha2] = makeAlpha(x, M)
% X contains the values of rank 1 and rank 2 alphas in one long array 1xM(M-1)/2.
% This function extracts those values and assigns them to alpha1 and alpha2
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
end