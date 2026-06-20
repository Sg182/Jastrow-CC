function output = SumESF(X, N, list)
%--------------------------------------------------------------------------
% Calculates the Nth Elementary Symmetric Function (ESF) associated with a 
% vector of M numbers X = ( x_1 , . . . , x_M ) such that the indecies in
% ‘list' are eliminated. The algorithm for carrying the sum is copied from:
% “Accurate validated and fast evaluation of elementary symmetric functions
% and its application,” Hao Jiang et al.
%
% Inputs:
%   x: is a 1xM dimentional array as explained above.
%   N: is the number of products in each summand. Must be an integer.
%--------------------------------------------------------------------------
if nargin > 2 
    X(unique(list)) = [];
end

M = length(X);
S = zeros(M, N + 1);
S(:, 0 + 1) = 1;
S(1, 1 + 1) = X(1);
for i = 2:M
    for j = max(1, i + N - M): min(i, N)
        S(i, j + 1) = S(i - 1, j + 1) + X(i)*S(i - 1, j);
    end
end
output = S(M, N+1);
end 