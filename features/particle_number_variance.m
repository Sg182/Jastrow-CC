function [delN, Np]= particle_number_variance(eta, N)
%==========================================================================
% Computes the uncertainty in particle number over AGP as
% delNp = <Np^2> - <Np>^2 = (2 + <Np>)<Np>.
%
% args:
%   eta: array of geminal coefficients.
%   N: number of pairs
%
% returns:
%   delN(array): uncertainty in particle number.   
%   Np(array): <Np> for all p=1:M. 
%==========================================================================
M = length(eta);
delN = zeros(M,1);
Np = zeros(M,1);
eta2 = eta.^2;
for p=1:M
    Np(p) = 2*eta2(p)*SumESF(eta2, N-1, [p]);
    delN(p) = (2 - Np(p))*Np(p);
end
end