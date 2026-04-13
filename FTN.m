sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
p = .9; %Bernouli parameter of the input
N = 1000; %range of left and right bits having ISI
M = 20000; %sample data points
histbin = 1000; %histogram bins
SNR = 1;
ii = 0;
r = rand(M,2*N);
r = (r<=p)-(r>p);
tau = [0.1 : 0.1 : 1];
mm = sqrt(SNR)*(2*p-1)*(1-tau)./tau;
MM = SNR*(4*p*(1-p)*(1-tau)./tau)+mm.^2;
epsilon = zeros(size(tau));
zeta1 = epsilon;
zeta2 = epsilon;
mineps1= epsilon;
mineps2 = epsilon;
g = sqrt(SNR)*sinc(ii-[-N+ii:ii-1 ii+1:N+ii]'.*tau);
gg = sqrt(SNR)*sinc(ii-ii*tau);
for i = 1 : length(tau) 
  data = r*g(:,i);
  [V,x] = histcounts(data,histbin);
  V = V/M;
  x = (x(1:end-1)+x(2:end))/2;
  zeta1(i) = V*qfunc(gg(i)-x');
  zeta2(i) = V*qfunc(gg(i)+x');

  pp = @(a) (MM(i)-mm(i)^2)./((a-mm(i)).^2+MM(i)-mm(i)^2);
  a2 = @(a) mm(i) - (MM(i)-mm(i)^2)./(a-mm(i));
  f = @(a) pp(a).*(qfunc(gg(i)-a))+(1-pp(a)).*(qfunc(gg(i)-a2(a)));
  [x,v]=fminunc(f,mm(i)+.1);
  mineps1(i)=v;
  f = @(a) pp(a).*(qfunc(gg(i)+a))+(1-pp(a)).*(qfunc(gg(i)+a2(a)));
  [x,v]=fminunc(f,mm(i)+.1);
  mineps2(i)=v;
  
end
epsilon = log((1-max(zeta1,zeta2))./min(zeta1,zeta2));
%epsilon = log(max([zeta1./(1-zeta2) ; (1-zeta2)./zeta1 ; zeta2./(1-zeta1) ; (1-zeta1)./zeta2]));
%epsilon_bound = log((1-max(mineps1,mineps2))./min(mineps1,mineps2));
plot(tau,epsilon)
%emp1 = qfunc(sqrt(SNR)*gg-(2*p-1)*sum(g));
%emp2 = qfunc(sqrt(SNR)*gg+(2*p-1)*sum(g));