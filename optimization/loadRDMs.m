% Loads the etas and RDMs from memeory. This is script is meant to be
% called inside the optimization loop. 

% Displayes which index is being run
c = num2str(G(n), '%+2.2f');
c_Gc = num2str(G_Gc(n), '%+2.2f');
fprintf(['\n ============= << Starting ', ...
        'index ',num2str(n), ' >> ============= \n']);    

c = num2str(G(n), '%+2.2f');
c_Gc = num2str(G_Gc(n), '%+2.2f');

% Import z02:
filename = ['RDMs/2-RDMs/twoRDM_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
z02 = importdata(address);    

% Import z04:
filename = ['RDMs/4-RDMs/fourRDM_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
z04 = importdata(address);

filename = ['Etas/Eta_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
eta = importdata(address);
eta = eta';
