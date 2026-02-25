function p=phi(x)

global alpha
%p=sqrt(x.^2+alpha);

%huber function, link: https://en.wikipedia.org/wiki/Huber_loss
absx=abs(x);
minax=min(alpha,absx);
p=minax.*absx-minax.^2/2;
p=p/alpha;

% iind=(abs(x)>alpha);
% y=x(iind);
% p(iind)=alpha*abs(y)-alpha^2/2;
% z=x(~iind);
% p(~iind)=z.^2/2;
% p=p';

%p=log(cosh(x));

%p=abs(x).^3;

%ax=abs(x);
%p=ax.*sqrt(ax);
%p=x.^2;

%ax=abs(x);
%p=ax.^(5/4);

%ax=abs(x);
%p=ax.*sqrt(sqrt(ax));

%ax=abs(x);
%p=ax.*sqrt(sqrt(ax));