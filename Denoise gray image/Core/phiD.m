function d=phiD(x)

global alpha
% d=x./sqrt(x.^2+alpha);

 %the gradient of huber function
 d=sign(x).*min(abs(x),alpha);
 d=d/alpha;

% iind=(abs(x)>alpha);
% y=x(iind);
% d(iind)=sign(y)*alpha;
% z=x(~iind);
% d(~iind)=z;
% d=d';

%d=tanh(x);

%d=3*x.*x.*sign(x);
%d=2*x;
%d=1.5*sqrt(abs(x)).*sign(x);

%d=1.3*abs(x).^(0.3).*sign(x);

%d=1.25*(abs(x).^(1/4)).*sign(x);

%d=1.25*sqrt(sqrt(abs(x))).*sign(x);

%d=1.25*sqrt(sqrt(abs(x))).*sign(x);