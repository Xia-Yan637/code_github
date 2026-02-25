function get=projectionTechnique(n,x,nprob)
%功能：投影技术

switch nprob
    
    case 1 %modified logarithmic problem
        if sum(x) <= n && min(x) > -1
            get = x;
        else
            get=quadprog(speye(n),-2*x,ones(1,n),n,[],[],-ones(n,1),[]);
        end
    
    case 2 %strictly convex problem I
        get=min(max(-2,x), 2);
    
    case 3
        get=max(0,x);
    
    case 4 %modified tridiagonal problem
        get=max(0,x);
    
    case 5 %nonsmooth problem 
         get=max(-3,x);
    
    case 6
         get=max(0,x);
    case 7
         get=max(0,x);
     
    otherwise 
        disp('this problem is not exist!!! ')
end

end