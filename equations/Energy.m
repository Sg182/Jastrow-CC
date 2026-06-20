function E = Energy(eta, eps, N, G, alpha_1, alpha_2)
% Calculates <AGP|e-J H eJ |AGP>. Where H = Sum{p} eps_p N_p - G*Sum{p,q} P^{dagger}_p P_q
%      eta: is a 1xM array of all eta's
%      eps: is the diagonal energy (epsilon defined in the Hamiltonian). 1xM array.
%      N: is the number of pairs. an integer.
%      G: Is the constant multiplying the two body part.
%      alpha_1: are the rank 1 alphas as defined in the problem. Must be 1xM array.
%      alpha_2: are the rank 2 alphas as defined in the problem. Must be MxM matrix.
%--------------------------------------------------------------------------
% The one-body part
M = length(eta);         % The number of orbitals.
E_1Body = 0;
for p=1:M 
    E_1Body = E_1Body + eps(p)*Np(eta, N, p);
end
%--------------------------------------------------------------------------
% The two-body part
Sum = 0;
% The off-diagonal terms (p=/=q):
for p= 1:M
    for q = 1:M 
        if p==q
        else
            % Calculates the eta-tilde's and x's:
            eta_tilde = eta.*(exp(2*alpha_2(q,:))./exp(2*alpha_2(p,:)));
            x = eta.*eta_tilde;            
            % Carrys out the sum:
            Sum = Sum + eta(p)*eta_tilde(q)*...
                  exp(2*alpha_2(p,q) + alpha_1(q)-alpha_1(p))*...
                  AGP_Overlap_sumESF(x, N-1, [p,q]);
        end
    end
end

%The diagonal terms (p=q):
E_2Body = Sum + N;    % Using analytical result. 
%--------------------------------------------------------------------------
% The energy:
E = E_1Body - G*E_2Body;
end