function output = ModifiedBroyden(fun, V_in, options)
%=========================================================================
% Implementing the modified Broyden’s method found in section II.B of the 
% following paper:PRC 78, 014318 (2008).
%
% Inputs:
%
%   fun: a function handle. fun is a function that accepts a vector x and 
%        returns a vector.
%
%   V_in: is the initial guess. Must be a 1xN array where N is the number 
%         of variables (or the dim of the problem). 
%
%   options: is a class with the following attributes:
%
%           M: the same M as in the paper; the algorithm saves information obtained
%              in M previous iterations and uses it to update the approximate
%              to the inverse Jacobian. The default value is 12.   
%
%           alpha: the alpha in eq. 6. The default value is -0.1.
%            
%           w: The weights w_n(n = 1,...,M) are associated with each previous
%               iteration. The default value is wn = 1 for all n.            
% 
%           w0: the error in the inverse Jacobian. The defualt value is
%               0.01
%
%           tolerance: the tolerance. The defualt value is 1e-10. 
% 
%           max_iter: the maximum number of iterations. The defualt value
%                     is 1000.
% 
%   Assign ‘Default’ to each attribute in order to make the program use 
%   the predefined values.
%
% Outputs:
%   output: the array of solutions. 1xN array.
%=========================================================================
if nargin < 3
    M = 200;
    alpha = -0.01;
    w = ones(1,M);
    w0 = 0.01;
    tolerance = 1e-8;
    max_iter = 1000;
else
    if options.M == 'Default'        
        M = 12;
        else 
            M =options.M;
    end    
    if options.alpha == 'Default'
        alpha = -0.1;
        else 
            alpha = options.alpha;
    end    
    if options.w == 'Default'        
        w = ones(1,M);
        else 
            w = options.w;
    end
    if options.w0 == 'Default'        
        w0 = 0.01;
        else 
            w0 = options.w0;
    end
    if options.tol == 'Default'        
        tolerance = 1e-10;
        else 
            tolerance = options.tol;
    end
    if options.max_iter == 'Default'        
        max_iter = 1000;
        else 
            max_iter = options.max_iter;
    end    
end

% Initializing variables and vectors:
I = @(x) fun(x) + x;
N = length(V_in);
F = zeros(M,N);
V = zeros(M,N);
delF = zeros(M,N);
u = zeros(M,N);

% =================================
%    * Start of the algorithm *  
% =================================
% If the first guess is good enough, return it as a solution:
F0 = I(V_in) - V_in;
if all(abs(F0) < tolerance)
    output = V_in;
    display(['The initial guess was accurate. Number of iterations: ', num2str(0)])
    return
end

% ...else, for m=1:
V(1,:) = V_in + alpha*F0;
F(1,:) = I(V(1,:)) - V(1,:);
if all(abs(F(1,:)) < tolerance)
    output = V(1,:);
    display(['The number of iterations is ', num2str(1)])
    return
end

%....else, for m > 1:
V(2,:) = V(1,:) - alpha*F(1,:);
F(2,:) = I(V(2,:)) - V(2,:);

m = 2;
BestSolution = V(m,:); 
BestNorm = norm(F(m,:), inf);
NORM = BestNorm;
while ( (NORM > tolerance) && m < M )        
    n = m - 1;
    % Computing the stuff in equations 7 & 8: 
    Norm = norm(F(n+1,:)-F(n,:));
    delF(n,:) = 1/Norm*(F(n+1,:)-F(n,:));
    delV = 1/Norm*(V(n+1,:)-V(n,:));
    u(n,:) = alpha*delF(n,:) + delV;        
    beta_inverse = w0^2*eye(M) + (w'.*delF)*(w'.*delF)';
    c = F(m,:)*(w'.*delF)';
    gamma = c/beta_inverse;
    
    % Now evaluating eq. 6:
    V(m+1,:) = V(m,:) + alpha*F(m,:) - sum((w.*gamma)'.*u);
    
    % Preparing the next iteration
    m = m + 1;
    F(m,:) = I(V(m,:)) - V(m,:);
    NORM = norm(F(m,:), inf);
    
    % Store the best solution
    if NORM < BestNorm
       BestSolution = V(m,:);
       BestNorm = NORM;
    end
    
    % Display the progress by far::
    disp(['Iteration : ', num2str(m), '. Error = ', num2str(NORM),...
         '. (Best error achieved: ', num2str(BestNorm), ')']); 
end

while ( (NORM > tolerance) && m <= max_iter)    
    % Computing the stuff in equations 7 & 8: 
    Norm = norm(F(M,:)-F(M-1,:));
    delV = 1/Norm*(V(M,:)-V(M-1,:));
    delF = [delF(2:end, 1:end); 1/Norm*(F(M,:)-F(M-1,:))];
    u = [u(2:end, 1:end); alpha*delF(M,:) + delV];
    beta_inverse = w0^2*eye(M) + (w'.*delF)*(w'.*delF)';
    c = F(M,:)*(w'.*delF)';
    gamma = c/beta_inverse;
   
    % Now evaluating eq. 6 and rearranging matrix 'V':
    V = [V(2:end, 1:end); V(M,:) + alpha*F(M,:) - sum((w.*gamma)'.*u)];
    
    % Preparing the next iteration and rearranging matrix 'F':
    m = m + 1;    
    F = [F(2:end, 1:end); I(V(M,:)) - V(M,:)];
    NORM = norm(F(M,:), inf);
    
    % Store the best solution by far:
    if NORM < BestNorm
       BestSolution = V(M,:);
       BestNorm = NORM;
    end    
    
    % Display the progress so far:
    disp(['Iteration : ', num2str(m), '. Error = ', num2str(NORM),...
         '. (Best error achieved: ', num2str(BestNorm), ')']); 
end

fprintf(['\n Job done. Error of the best solution: ', num2str(BestNorm), '\n'])
output = BestSolution;
end