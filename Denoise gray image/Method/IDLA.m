function [recimg,objective,time,iter, all_obj]=IDLA(img,ind,epsilon,maxiter,para)
    % Function to find the minization of the function by nonlinear CG type method.
    % Input: 
    %   maxiter --- maximum number of iterations allowed
    %   epsilon --- the stop criteria
    %      type --- the search direction 
    %   img --- the noise image
    %   ind --- a boolean matrix. If the (i,j)-entry is true, then (i,j)-entry of the image is a noise.
    %Output:
    %   recimg  --- the recovered image
    %   iter --- the number of iterations
    %   t --- the cpu time.
    %%
    if nargin < 3
        maxiter = 10000;
        epsilon = 1e-5;
    elseif nargin < 4
        epsilon = 1e-5;
    end
    %% the line search parameters and relaxation factor
    gamma = para.gamma;     % the initial guess for the line search approach
    sigma = para.sigma;     % the coefficient for the line search approach
    tau = para.tau;         % the compression ratio for the line search approach
    alpha_try = para.alpha;     % the coefficient of the inertial step
    rho = para.rho;         % the relaxation factor (projection)
    %% Initial information
    Switch = para.switch;
    model = para.model;
    %%
    % if mask=1, it is a noised point, else it is unnoised.
    % rimg is the recovered image.
    % m1 m2 m3 m4 are masks which.
 
    % state some global variables
    global mask rimg m1 m2 m3 m4 mmask;
    global alpha
    alpha=10;


    [nn,mm]=size(ind);
    rimg=img; % the noise image
    mask=ind; % the pixes index of noise(1/0)
    % use reflection boundary condition.
    maskext=[mask(:,1) mask mask(:,mm)];
    maskext=[maskext(1,:);maskext;maskext(mm,:)];

    m1=2-maskext(2:nn+1,1:mm); % left center
    m2=2-maskext(2:nn+1,3:mm+2); % right center
    m3=2-maskext(1:nn,2:mm+1); % up center
    m4=2-maskext(3:nn+2,2:mm+1); % down center
    
    m5=2-maskext(1:nn,1:mm); % left upper corner
    m6=2-maskext(3:nn+2,1:mm); % left lower corner
    m7=2-maskext(1:nn,3:mm+2); %right upper corner
    m8=2-maskext(3:nn+2,3:mm+2); % right lower corner

    mmask=[m1(mask) m2(mask) m3(mask) m4(mask) m5(mask) m6(mask) m7(mask) m8(mask)]; % extract the noise pixes    
    %%
    %=========================== main algorithm ===========================
    format long;
    verbose = 0;
    Step=0:10; % Generating a vector [0,1,2,3,4]
    nextStep=Step(1);
    finish=0;
    iter=1;
    all_obj = [];
    NF=0;
    time=tic; % initialize the clock
    
    while finish == 0
        loop=1;
        while loop==1
            switch nextStep
              %%
                case Step(1) % Initialization
                    % initial search direction
                    x0 = img(ind);
                    [fxval,dfxval]=evalf(x0,3); %old_fxval: the value of objective function, old_dfxval: the value of negative gradient
                    NF=NF+1;
                    Fx0=-dfxval; % the gradient objective of function
                    x0_old = x0;
                    nextStep=Step(2);
                    
                case Step(2) % Compute the inertial step
                    if iter==1
                        alpha_ = alpha_try;
                    else
                        if Switch==1
                            alpha_ = min(alpha_try,1/(norm(x0-x0_old)*iter^2));
                        elseif Switch==2
                            alpha_ = min(alpha_try,1/(iter*norm(x0-x0_old))^2);
                        elseif Switch==3
                            alpha_ = min(alpha_try,1/(iter^2*norm(x0-x0_old))^2);
                        else
                            alpha_ = alpha_try;
                        end
                    end
                    y0 = x0 + alpha_* (x0 - x0_old);
                    [~,old_dfyval]=evalf(y0,3);
                    Fy0 = -old_dfyval; % the gradient objective of function
                    NF=NF+1;
                    nextStep=Step(3);
                    
                case Step(3) % Compute the search direction
                    if iter==1
                       dk = -Fy0; 
                    else
                        %==================================================
                        sk = t*dk;
                        yk = Fy0 - Fz0 + 0.5*sk;
                        mukk = norm(yk)/norm(dk) + max(0, -dk'*yk/norm(dk)^2);
                        zkk = yk + mukk*dk;
                        
                        bkk = sk'*zkk/norm(sk)^2 - Fy0'*zkk/(Fy0'*sk);
                
                        term1 = (norm(zkk)^2 - bkk^2*norm(sk)^2 - (sk'*zkk)^2/norm(sk)^2)/(2*bkk*norm(sk)^2);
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

                        %==================================================
                    end
                    nextStep=Step(4);
                    
                case Step(4) % Line search approach
                    Normdk = norm(dk);
                    Normdk2 = Normdk^2;
                    if model==1
                        t = gamma;
                        z0_new = y0+t*dk;
                        %Fz0_new = problem(n,z0_new,nprob);
                        [~,old_dfzval]=evalf(z0_new,3);
                        Fz0_new = - old_dfzval;
                        NF = NF+1;
                        Fz0_newtdk = -Fz0_new'*dk;
                        % check the Armijo-type line search condition
                        while Fz0_newtdk < sigma*t*Normdk2 && t>10^-6  
                            % the Armijo-type line search condition violated
                            t = t*tau;
                            z0_new = y0+t*dk;
                            %Fz0_new = problem(n,z0_new,nprob);
                            [~,old_dfzval]=evalf(z0_new,3);
                            Fz0_new = - old_dfzval;
                            NF = NF+1;
                            Fz0_newtdk = -Fz0_new'*dk;
                        end %%% End Armijo-type line search %%%
                    elseif model==2
                        t = gamma;
                        z0_new = y0+t*dk;
                        %Fz0_new = problem(n,z0_new,nprob);
                        [~,old_dfzval]=evalf(z0_new,3);
                        Fz0_new = - old_dfzval;
                        NF = NF+1;
                        NormFz0_new = norm(Fz0_new);
                        Fz0_newtdk = -Fz0_new'*dk;
                        % check the Armijo-type line search condition
                        while Fz0_newtdk < sigma*t*NormFz0_new*Normdk2 && t>10^-6  
                            % the Armijo-type line search condition violated
                            t = t*tau;
                            z0_new = y0+t*dk;
                            %Fz0_new = problem(n,z0_new,nprob);
                            [~,old_dfzval]=evalf(z0_new,3);
                            Fz0_new = - old_dfzval;
                            NF = NF+1;
                            NormFz0_new = norm(Fz0_new);
                            Fz0_newtdk = -Fz0_new'*dk;
                        end %%% End Armijo-type line search %%%
                    elseif model==3
                        t = gamma;
                        z0_new = y0+t*dk;
                        %Fz0_new = problem(n,z0_new,nprob);
                        [~,old_dfzval]=evalf(z0_new,3);
                        Fz0_new = - old_dfzval;
                        NF = NF+1;
                        NormFz0_new = norm(Fz0_new);
                        Fz0_newtdk = -Fz0_new'*dk;
                        % check the Armijo-type line search condition
                        while Fz0_newtdk < sigma*t*NormFz0_new/(1+NormFz0_new)*Normdk2 && t>10^-6  
                            % the Armijo-type line search condition violated
                            t = t*tau;
                            z0_new = y0+t*dk;
                            %Fz0_new = problem(n,z0_new,nprob);
                            [~,old_dfzval]=evalf(z0_new,3);
                            Fz0_new = - old_dfzval;
                            NF = NF+1;
                            NormFz0_new = norm(Fz0_new);
                            Fz0_newtdk = -Fz0_new'*dk;
                        end %%% End Armijo-type line search %%%
                    else
                        t = gamma;
                        z0_new = y0+t*dk;
                        %Fz0_new = problem(n,z0_new,nprob);
                        [~,old_dfzval]=evalf(z0_new,3);
                        Fz0_new = - old_dfzval;
                        NF = NF+1;
                        NormFz0_new = norm(Fz0_new);
                        Fz0_newtdk = -Fz0_new'*dk;
                        % check the Armijo-type line search condition
                        while Fz0_newtdk < sigma*t*max(0.001,min(0.8,NormFz0_new))*Normdk2 && t>10^-6  
                            % the Armijo-type line search condition violated
                            t = t*tau;
                            z0_new = y0+t*dk;
                            %Fz0_new = problem(n,z0_new,nprob);
                            [~,old_dfzval]=evalf(z0_new,3);
                            Fz0_new = - old_dfzval;
                            NF = NF+1;
                            NormFz0_new = norm(Fz0_new);
                            Fz0_newtdk = -Fz0_new'*dk;
                        end %%% End Armijo-type line search %%%
                    end 
                    nextStep=Step(5);
                    
                case Step(5) % Projection operator
                    z0 = z0_new;
                    Fz0 = Fz0_new;
                    NormFz0 = NormFz0_new;
                    xik = t*Fz0_newtdk/NormFz0^2;
                    x1 = y0-rho*xik*Fz0; % Next point
                    
                    [fx1val,dfx1val]=evalf(x1,3);
                    %Fx1 = - old_dfx1val;
                    NF = NF+1;
                    nextStep=Step(6);

                case Step(6) % Update the iteration
                    xtol=norm(x1-x0)/norm(x0);
                    ftol=abs(fx1val-fxval)/abs(fxval);
                    if verbose
                        fprintf('xtol=%.3e, ftol=%.3e at steps %d\n',xtol,ftol,iter); 
                    end
                    
                    all_obj = [all_obj, ftol];
                    if (ftol<=epsilon) || ( xtol<=epsilon) || iter > maxiter % jump to the loop
                        nextStep=Step(7);
                        break;
                    end
                    
                    x0_old = x0;
                    y0_old = y0;
                    z0_old = z0;
                    
                    Fx0_old = Fx0;
                    Fy0_old = Fy0;
                    
                    x0 = x1;
                    fxval = fx1val;
                    dfxval = dfx1val;
                    
                    nextStep=Step(2);
                    iter=iter+1;
                    
                case Step(7) % Exit the algorithm
                    loop = 0;
                    
            end  % for switch
        end % for while loop
        finish=1;
    end % for while finish
    %%
    if iter > maxiter
        time=toc(time);
        objective=[];
        recimg=rimg;
        recimg(ind)=x1;
    else
        time=toc(time);
        objective=fx1val;
        recimg=rimg;
        recimg(ind)=x1;
    end
    end % for function









