function output = NpNqH(eta, eps, N, G, alpha1, alpha2, list)
% This function calculates <AGP| Np Nq (e -J H eJ) |AGP>.
%       eta: The normalized germinal coefficients; 1xM array,
%            where M is the number of orbitals.
%       eps: the diaginal energy; 1xM array.
%       N: the number of paits; an integer.
%       G: is the coefficient multiplying the 2 body part ; an integer. 
%       alpha1: Is the rank 1 alphas associated with J1; 1xM array.
%       alpha2: Is the rank 2 alphas associated with J2;  MxM matrix.
%       list: 1x2 array containing the indecies of Np and Nq.
%--------------------------------------------------------------------------
% Definitions: 
M = length(eta);        % The number of orbitals.
r = list(1);
s = list(2);
%--------------------------------------------------------------------------
% The one-body part
oneBody = 0;
for p=1:M
    oneBody = oneBody + eps(p)*NpNqNr(eta, N, [r,s,p]);
end
%--------------------------------------------------------------------------
% The two-body part
twoBody = 0;
for p=1:M
    for q=1:M
        % Calculates the eta-tilde's and x's:
        eta_tilde = eta.*(exp(2*alpha2(q,:))./exp(2*alpha2(p,:)));
        x = eta.*eta_tilde;
        % Carrys out the sum:
        if ~(p==r || q==r || p==s || q==s)
            twoBody = twoBody + eta(p)*eta_tilde(q)*...
                      eta(r)*eta_tilde(r)*eta(s)*eta_tilde(s)*...
                      exp(2*alpha2(p,q) + alpha1(q)-alpha1(p))*...
                      AGP_Overlap_sumESF(x, N-3, [p,q,r,s]);
        elseif p==s && r==s
            twoBody = twoBody + eta(r)*eta_tilde(q)*...
                      exp(2*alpha2(p,q) + alpha1(q)-alpha1(p))*...
                      AGP_Overlap_sumESF(x, N-1, [r,q]);
        elseif p==s && ~(p==r || q==r)
            twoBody = twoBody + eta(p)*eta_tilde(q)*...
                      exp(2*alpha2(p,q) + alpha1(q)-alpha1(p))*...
                      eta(r)*eta_tilde(r)*AGP_Overlap_sumESF(x, N-2, [p,r,q]);
        elseif p==r && ~(p==s || q==s)
            twoBody = twoBody + eta(p)*eta_tilde(q)*...
                      exp(2*alpha2(p,q) + alpha1(q)-alpha1(p))*...
                      eta(s)*eta_tilde(s)*AGP_Overlap_sumESF(x, N-2, [p,s,q]);            
        end
    end
end
%--------------------------------------------------------------------------
% <NpNqH> = 1Body - G*2body
output = oneBody - G*twoBody;
end