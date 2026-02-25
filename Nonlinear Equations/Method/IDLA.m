% Paper: 11. IDLA - An inertial Dai-Liao conjugatemethod for convex constrained monotone equations that avoids the direction of maximum magnification

function [Tcpu,NF,Itr,NormF] = IDLA(para, n, x0, nprob) 
% NO: 
% Switch: selecting the inertial extrapolation steplength
% model:
% x0:
% para: 

format long

% start the clock
tic;

%% the number of itrations
% Itr=0;   

%% Initial information
%[nprob,~]=init(NO);
Switch = para.switch;
model = para.model;

%% the stopping criterion
epsilon=1e-6;
epsilon1=1e-7;

%% the line search parameters and relaxation factor
k_max = para.Itr_max;   % the maximum number of iterations
gamma = para.gamma;     % the initial guess for the line search approach
sigma = para.sigma;     % the coefficient for the line search approach
tau = para.tau;         % the compression ratio for the line search approach
alpha_try = para.alpha;     % the coefficient of the inertial step
rho = para.rho;         % the relaxation factor (projection)
%alpha_try = 0.2;

%fprintf('%s & %s & LSmodel=%d & gamma=%.4f & sigma=%.4f & tau=%.4f & Switch=%.4f & rho=%.4f\n', ... 
%    nprob,method,model,gamma,sigma,tau,Switch,rho);

%% compute the search direction
%Fx0 = feval(nprob,x0,1);   % evaluate the function value specified by nprob at x0
Fx0 = problem(n,x0,nprob);
NF = 1;  
NormFx0 = norm(Fx0);                   
x0_old = x0;
L1 = 0;
     
for k=1:k_max
    
    if k==1 && NormFx0<=epsilon
        L1 = 1;
        NormF = NormFx0; % the final norm of equations
        break; 
    end
    if k==1
        alpha = alpha_try;
    else
        if Switch==1
            alpha = min(alpha_try,1/(norm(x0-x0_old)*k^2));
        elseif Switch==2
            alpha = min(alpha_try,1/(k*norm(x0-x0_old))^2);
        elseif Switch==3
            alpha = min(alpha_try,1/(k^2*norm(x0-x0_old))^2);
        else
            alpha = alpha_try;
        end
    end
    %% compute the inertial step %%
    y0 = x0+alpha*(x0-x0_old);
    %Fy0 = feval(nprob,y0,1);
    Fy0 = problem(n,y0,nprob);
    

    
    NF = NF+1;
    NormFy0 = norm(Fy0);
    if NormFy0<=epsilon
        L1 = 1;
        NormF = NormFy0;   % the final norm of equations
        break; 
    end
    
    %% compute the initial direction %%
    if k==1
        dk = -Fy0;
    else
        % update the search direction =============================
%         w0 = Fy0-Fy0_old;
%         NormFy0_old = norm(Fy0_old);
%         dktw0 = dk'*w0;
%         Fy0tFy0_old = Fy0'*Fy0_old;
%         numerator = NormFy0^2-max(0,NormFy0/NormFy0_old*Fy0tFy0_old);
%         denominator = max(NormFy0^2,max(3*Normdk*NormFy0,dktw0));   
%         betak = numerator/denominator;
%         dk = -Fy0+betak*dk;
        %==================================================================
        sk = t*dk;
        yk = Fy0 - Fz0 + 0.2*sk;
        mukk = norm(yk)/norm(dk) + max(0, -dk'*yk/norm(dk)^2);
        zkk = yk + mukk*dk;
        
        bkk = sk'*zkk/norm(sk)^2 - Fy0'*zkk/(Fy0'*sk);
        term1 = (norm(zkk)^2-bkk^2*norm(sk)^2-(sk'*zkk)^2/norm(sk)^2)/(2*bkk*norm(sk)^2);
        term2 = sqrt( (norm(zkk)^2 - bkk^2*norm(sk)^2 - (sk'*zkk)^2/norm(sk)^2)^2 + 4*bkk^2*norm(sk)^2*norm(zkk)^2 )/(2*bkk*norm(sk)^2);
        tk1 = term1 - term2;
        tk2 = term1 + term2;
        
        if abs(bkk) < 10^(-6) | abs(Fy0'*sk) < 10^(-6)
           tkk = 1*norm(zkk)^2/(sk'*zkk);
        else
           tkk = max([tk1, tk2, 1*norm(zkk)^2/(sk'*zkk)]);
        end
        
        betak = Fy0'*zkk/(dk'*zkk) - tkk*Fy0'*sk/(dk'*zkk);
        
        dk = -Fy0 + betak*dk;
        %==================================================================
        
    end
    Normdk = norm(dk);
    if Normdk<epsilon1
        L1 = 1;
        NormF = NormFy0;
        break;
    end
    Normdk2 = Normdk^2;
    Fy0_old = Fy0;
    y0_old = y0;
    
    %%% Start Armijo-type line search  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % model=1 means -F(zk)'*dk ¡Ý sigma*tk*norm(dk)^2
    % model=2 means -F(zk)'*dk ¡Ý sigma*tk*norm(F(zk))*norm(dk)^2
    % model=3 means -F(zk)'*dk ¡Ý sigma*tk*norm(F(zk))/(1+norm(F(zk)))*norm(dk)^2
    % model=4 means -F(zk)'*dk ¡Ý sigma*tk*max(lambda,min(nu,norm(Fz_new,2)))*norm(dk)^2
    if model==1
        t = gamma;
        z0_new = y0+t*dk;
        %Fz0_new = feval(nprob,z0_new,1);
        Fz0_new = problem(n,z0_new,nprob);
        NF = NF+1;
        Fz0_newtdk = -Fz0_new'*dk;
        % check the Armijo-type line search condition
        while Fz0_newtdk < sigma*t*Normdk2 && t>10^-6  
            % the Armijo-type line search condition violated
            t = t*tau;
            z0_new = y0+t*dk;
            %Fz0_new = feval(nprob,z0_new,1);
            Fz0_new = problem(n,z0_new,nprob);
            NF = NF+1;
            Fz0_newtdk = -Fz0_new'*dk;
        end %%% End Armijo-type line search %%%
        NormFz0_new = norm(Fz0_new);
    elseif model==2
        t = gamma;
        z0_new = y0+t*dk;
        %Fz0_new = feval(nprob,z0_new,1);
        Fz0_new = problem(n,z0_new,nprob);
        NF = NF+1;
        NormFz0_new = norm(Fz0_new);
        Fz0_newtdk = -Fz0_new'*dk;
        % check the Armijo-type line search condition
        while Fz0_newtdk < sigma*t*NormFz0_new*Normdk2 && t>10^-6  
            % the Armijo-type line search condition violated
            t = t*tau;
            z0_new = y0+t*dk;
            %Fz0_new = feval(nprob,z0_new,1);
            Fz0_new = problem(n,z0_new,nprob);
            NF = NF+1;
            NormFz0_new = norm(Fz0_new);
            Fz0_newtdk = -Fz0_new'*dk;
        end %%% End Armijo-type line search %%%
    elseif model==3
        t = gamma;
        z0_new = y0+t*dk;
        %Fz0_new = feval(nprob,z0_new,1);
        Fz0_new = problem(n,z0_new,nprob);
        NF = NF+1;
        NormFz0_new = norm(Fz0_new);
        Fz0_newtdk = -Fz0_new'*dk;
        % check the Armijo-type line search condition
        while Fz0_newtdk < sigma*t*NormFz0_new/(1+NormFz0_new)*Normdk2 && t>10^-6  
            % the Armijo-type line search condition violated
            t = t*tau;
            z0_new = y0+t*dk;
            %Fz0_new = feval(nprob,z0_new,1);
            Fz0_new = problem(n,z0_new,nprob);
            NF = NF+1;
            NormFz0_new = norm(Fz0_new);
            Fz0_newtdk = -Fz0_new'*dk;
        end %%% End Armijo-type line search %%%
    else
        t = gamma;
        z0_new = y0+t*dk;
        %Fz0_new = feval(nprob,z0_new,1);
        Fz0_new = problem(n,z0_new,nprob);
        NF = NF+1;
        NormFz0_new = norm(Fz0_new);
        Fz0_newtdk = -Fz0_new'*dk;
        % check the Armijo-type line search condition
        while Fz0_newtdk < sigma*t*max(0.001,min(0.8,NormFz0_new))*Normdk2 && t>10^-6  
            % the Armijo-type line search condition violated
            t = t*tau;
            z0_new = y0+t*dk;
            %Fz0_new = feval(nprob,z0_new,1);
            Fz0_new = problem(n,z0_new,nprob);
            NF = NF+1;
            NormFz0_new = norm(Fz0_new);
            Fz0_newtdk = -Fz0_new'*dk;
        end %%% End Armijo-type line search %%%
    end 
    Fz0 = Fz0_new;
    NormFz0 = NormFz0_new;
%     if NormFz0<=epsilon
%         L1 = 1;
%         NormF = NormFz0; % the final norm of equations
%         break;
%     end
    xik = t*Fz0_newtdk/NormFz0^2;
    z1 = y0-rho*xik*Fz0; % 
    % compute the next iteration 
    %x1 = feval(nprob,z1,2); % projection technique
    x1 = projectionTechnique(n,z1,nprob);
    %Fx1 = feval(nprob,x1,1);
    Fx1 = problem(n,x1,nprob);
    NF = NF+1;
    NormFx1 = norm(Fx1);
    if NormFx1<=epsilon
        L1 = 1;
        NormF = NormFx1;
        break;
    end
    
    % update the iteration
    x0_old = x0;
    x0 = x1;
    Fx0_old = Fx0;
    Fx0 = Fx1;
    NormFx0 = NormFx1;
   
end
if L1==1
    Itr = k;
    Tcpu = toc;
else
    NF = NaN;
    Itr = NaN;
    Tcpu = NaN;
    NormF = NaN;
end
