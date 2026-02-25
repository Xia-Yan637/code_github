function g = problem(n,x,nprob)
%功能：用于求解凸约束非线性方程组问题
%输入：n：自变量维数；x：自变量；npro：问题序号
%输出：g：函数值

    switch nprob
        
        case 1 %modified logarithmic problem
            g = log(x+1)-x./n;
        
        case 2 %strictly convex problem I
            g = exp(x)-1;
        
        case 3
            g = exp(x).^2+3.*sin(x).*cos(x)-1; 
        
        case 4 %modified tridiagonal problem
            g = zeros(n,1);
            g(1)=x(1)-exp(cos((x(1)+x(2))/2));
            for i=2:n-1
               g(i)= x(i)-exp(cos((x(i-1)+x(i)+x(i+1))/i));
            end
            g(n)=x(n)-exp(cos((x(i-1)+x(n))/n));
        
        case 5 %nonsmooth problem 
            g = 2.*x-sin(abs(x));
        
        case 6
            g = cos(x) + x - 1;
        case 7
            g = zeros(n,1);
            g(1) = 2*x(1)-x(2)+exp(x(1))-1;
            for i = 2:n-1
                g(i) = -x(i-1)+2*x(i)-x(i+1)+exp(x(i))-1;
            end
            g(n) = -x(n-1)+2*x(n)+exp(x(n))-1;
        
        otherwise 
            disp('this problem is not exist!!! ')
    end
end

