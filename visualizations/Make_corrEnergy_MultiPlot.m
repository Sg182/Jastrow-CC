%%=========================================================================
% Function to make correlation energy plots for the pairing Hamiltonian. A 
% file containing the HF and FCI energy should be in the current directory.  
%
% Inputs:------------------------------------------------------------------
%   E_plot: a struct containing the HF, FCI and PBCS energies. Each of
%   those must be mx1 arrays of appropriate size.
%   Energy_arrays: Array containing the energies to plot, I.e. 
%   [E1, E2, ...En]. Each Ei are vectors of dimension m x 1 where ms is the
%   total number of G points.  
%   x: the G values corresponding to the x-axis
%   Name(optional): nx1 cell of strings corresponding to the names of each
%   line in the plot. 
%   Range(optional): You may specify a range on the axis when plotting. 
%   1xk where k < dim(x). 
%
% Output:------------------------------------------------------------------
%   fig: a handle to the figure. 
%
% -------------------------------------------------------------------------
%   Author: Armin Khamoshi
%   Last modified: Feb 24, 2020
%%=========================================================================
function fig = Make_corrEnergy_MultiPlot(x, E_plot, Energy_arrays, Names, Range)

% If the user has specified a range, store only the segment of energy 
% arrays that falls in that range :
if nargin > 4
    E_FCI  = E_plot.E_FCI(Range);
    E_HF   = E_plot.E_HF(Range);
    E_PBCS = E_plot.E_PBCS(Range);    
    Energy_arrays = Energy_arrays(Range, :);
    x = x(Range);
else 
    % Extract the energies for 'E_plot'
    E_FCI  = E_plot.E_FCI;
    E_HF   = E_plot.E_HF;
    E_PBCS = E_plot.E_PBCS;
end

% Defining variables for the plots
E_corr = (Energy_arrays - E_HF)./(E_FCI - E_HF);
Ec_AGP = (E_PBCS - E_HF)./(E_FCI - E_HF);

% Define some defaut colors
colors = lines;
colors = [ colors(1,:); colors(3:end,:) ];

% Plot the defaults
fig = figure;
hold on

% AGP error
p(1) = plot(x, Ec_AGP, 'r'); 
p(1).Marker = 'o';
p(1).MarkerFaceColor = 'r';
p(1).DisplayName = 'AGP';

% Plot the energies
len = size(Energy_arrays, 2);
for i= 1:len
    p(i) = plot(x, E_corr(:,i) ); 
    p(i).Color = colors(i, :);
    p(i).Marker = 'o';
    set(p(i), 'markerfacecolor', get(p(i), 'color')); 
    
    % Add the labels of each plot if the user has specified the names
    if nargin > 3
        p(i).DisplayName = Names{i};
    else 
        p(i).DisplayName = ['Energy ', num2str(i)];
    end
end

% Exact 
p(end) = plot(x, ones(1,length(x)));
p(end).LineStyle = '--';
p(end).Color = 'k';
p(end).DisplayName = 'Exact';

% Axes labels
xlabel('G/G_c')
ylabel('E_{corr} / E_{corr}^{(Exact)}')

hold off
legend('Location', 'southeast')

end