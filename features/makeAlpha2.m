function alpha2 = makeAlpha2(x, M)
% Creates a symmetric matrix corresponding to alpha2
matrix = zeros(M,M);
k = 1;
for i=2:M
    for j=1:i-1
        matrix(i,j) = x(k);
        matrix(j,i) = matrix(i,j);
        k = k+1;
    end
end
alpha2 = matrix;
end