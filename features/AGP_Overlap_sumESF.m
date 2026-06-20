function output = AGP_Overlap_sumESF(x, k, list)
%--------------------------------------------------------------------------
% Calculates the overlap of AGP wave function. Recall that the overlap of M
% orbitals and N pairs is (N!)^2 times the  Nth Elementary Symmetric
% Function (ESF) associated with a vector of M numbers X = ( x_1 , . . . ,
% x_M ) where x_i = eta_i^2.  AGP_Overlap_sumESF uses sumESF algorithm found 
% in the following paper to carry out the sum: “Accurate validated and fast
% evaluation of elementary symmetric functions and its application,” Hao
% Jiang et al (2016).
%
% Inputs:
%   x: must be a 1xM array, where M is the number of orbitals. Also recall x_i = eta_i^2. 
%   k: is the number of products in the sum. Must be an integer.
%   list: a 1D array; it contains the orbital numbers that must be eliminated 
%         in the sum.
%
% Author: Armin Khamoshi
% Last modified: Sept  21, 2018
%--------------------------------------------------------------------------
if nargin > 2 
    x(unique(list)) = [];
end

% sumESF algorithm:
M = length(x);
S = zeros(M, k + 1);
S(:, 0 + 1) = 1;
S(1, 1 + 1) = x(1);
for i = 2:M
    for j = max(1, i + k - M): min(i, k)
        S(i, j + 1) = S(i - 1, j + 1) + x(i)*S(i - 1, j);
    end
end
output = S(M, k+1);
end
