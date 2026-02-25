clear all
clc
format long
format compact
%% 
addpath Method
rand('seed',456);
%%
para.Itr_max = 3000;    % Maximum iterations
para.gamma = 1;         % the initial guess for the line search approach
para.sigma = 0.0001;    % the coefficient for the line search approach 
para.tau = 0.55;        % the compression ratio for the line search approach
para.rho = 1.55;        % the relaxation factor (projection)
para.alpha = 0.015;     % the coefficient of the inertial step

para.switch = 2;        % the type of the inertial step
para.model = 4;         % the type of the line search approach

%%
% the set of problems - Selected
N = [1, 2, 3, 4,  5, 6, 7];


% the dimension of varaibles
n = [5000 10000 50000 100000 150000];


% the set of initial point
I = 1:8;

% The set of algorithm
algorithm_set = {'LCGP11', 'IDFPI', 'IDLA', 'IHCGPB', 'MHSPM'};


%%
TYPE = 0;
if TYPE == 0
    fid = fopen('result/data_results.txt','w');  
    problem_set = N;
    for i = problem_set % problems
        for j = 1:length(n) % dimension
            dim = n(j); 
            for k = I % intial point
                x0 = init(dim, k);
                row_table = [];
                for l = 1:length(algorithm_set) % algorith0
                    fprintf('Problem: %d, Dim: %d, Inti: %d, algorithm: %s\n',i,dim,k,algorithm_set{l});
                    [Tcpu,NF,Itr,NG] = feval(algorithm_set{l},para,dim,x0,i); 
                    row_table = [row_table,Tcpu,NF,Itr,NG];
                end
                %fprintf(fid,'%d %d %d %.2e %d %d %.2e %.2e %d %d %.2e %.2e %d %d %.2e\n',i,dim,k,row_table);
                str = ['%d %d %d'];
                for kk = 1:length(algorithm_set)
                    str = [str,' ','%.2e %d %d %.2e']; 
                end
                str = [str,'\n'];
                fprintf(fid,str,i,dim,k,row_table);
            end
        end
    end
    fclose(fid);
%%
else
%%
    % data=textread('result/data_results.txt'); % read the text file
    % 
    % algorithm_set = {'IHPHCGP', 'IDFPI', 'IDLA', 'IHCGPB', 'MHSPM'};
    % [row,col]=size(data);
    % 
    % TIME = data(:,4:4:col);
    % ITER = data(:,6:4:col);
    % NFF = data(:,5:4:col);
    % 
    % figure(1);
    % perf_result(TIME,'logplot');
    % xlabel('\tau','Interpreter','tex','FontSize',30);
    % xlim([0,3])
    % ylabel('\rho(\tau)','Interpreter','tex','FontSize',30);
    % h1=legend(algorithm_set,'Location','SouthEast');
    % set(h1,'Fontname', 'Times New Roman','FontWeight','bold','FontSize',25);
    % set(gca,'FontName','Times New Roman','FontSize',27,'LineWidth',2);
    % %saveas(gcf,['result/CPU.jpg']);
    % print(gcf,'-djpeg','-r600','result/CPU.jpg')
    % hold off
    % 
    % figure(2);
    % perf_result(NFF,'logplot');
    % xlabel('\tau','Interpreter','tex','FontSize',30);
    % xlim([0,3])
    % ylabel('\rho(\tau)','Interpreter','tex','FontSize',30);               
    % h1=legend(algorithm_set,'Location','SouthEast');
    % set(h1,'Fontname', 'Times New Roman','FontWeight','bold','FontSize',25);
    % set(gca,'FontName','Times New Roman','FontSize',27,'LineWidth',2);
    % %saveas(gcf,['result/NFF.jpg']);
    % print(gcf,'-djpeg','-r600','result/NFF.jpg')
    % hold off
    % 
    % figure(3);
    % perf_result(ITER,'logplot');
    % xlabel('\tau','Interpreter','tex','FontSize',30);
    % xlim([0,3])
    % ylabel('\rho(\tau)','Interpreter','tex','FontSize',30);
    % h1=legend(algorithm_set,'Location','SouthEast');
    % set(h1,'Fontname', 'Times New Roman','FontWeight','bold','FontSize',25);
    % set(gca,'FontName','Times New Roman','FontSize',27,'LineWidth',2);
    % %saveas(gcf,['result/NI.jpg']);
    % print(gcf,'-djpeg','-r600','result/NI.jpg')
    % hold off
end
%%



