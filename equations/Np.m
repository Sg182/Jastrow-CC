function output = Np(eta, N, p)
% Calculates the <AGP|Np|AGP>
%       eta: The normalized germinal coefficient
%       N: number of pairs.
%       p: is the orbital index of Np. 
%--------------------------------------------------------------------------
output = eta(p)^2*AGP_Overlap_sumESF(eta.^2, N-1, p);
end