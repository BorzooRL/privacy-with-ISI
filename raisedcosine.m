sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
beta = 0.25; %roll-off factor
rc = @(x) ((x ~= 1/(2*beta)) & (x ~= -1/(2*beta))).*sinc(x+.00001).*cos(beta*pi*(x+.00001))./(1-(2*beta*(x+.00001)).^2) + ~((x ~= 1/(2*beta)) & (x ~= -1/(2*beta))).*pi/4*sinc(1/(2*beta));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
p = .999; %Bernouli parameter of the input
N = 100; %range of left and right bits having ISI
M = 30000; %sample data points
histbin = 1000; %histogram bins
SNR = 1;
r = rand(M,2*N);
r = (r<=p)-(r>p);
%tau = [0 0.05 0.1 : 0.1 : 1];
t0 = [0:0.1:1];
% mm = (2*p-1)*(1-sinc(t0))*sqrt(SNR);
% MM = SNR*(4*p*(1-p)*(1-(sinc(t0)).^2))+mm.^2;
% LB = qfunc(sqrt(SNR)*sinc(t0)+mm)+qfunc(sqrt(SNR)*sinc(t0)-mm);
epsilon = zeros(size(t0));
zeta1 = epsilon;
zeta2 = epsilon;
% minzeta1= epsilon;
% minzeta2 = epsilon;
% MP = epsilon;
g = sqrt(SNR)*rc([-N:-1 1:N]'+t0);
for i = 1 : length(t0) 
  data = r*g(:,i);
  [V,x] = histcounts(data,histbin);
  V = V/M;
  x = (x(1:end-1)+x(2:end))/2;
  zeta1(i) = V*qfunc(sqrt(SNR)*rc(t0(i))-x');
  zeta2(i) = V*qfunc(sqrt(SNR)*rc(t0(i))+x');
%   pp = @(a) (p~=1)*(MM(i)-mm(i)^2)./((a-mm(i)).^2+MM(i)-mm(i)^2);
%   a2 = @(a) mm(i) - (MM(i)-mm(i)^2)./(a-mm(i));
%   f = @(a) pp(a).*(qfunc(sqrt(SNR)*sinc(tau(i))-a))+(1-pp(a)).*(qfunc(sqrt(SNR)*sinc(tau(i))-a2(a)));
%   [x,v]=fminunc(f,mm(i)+.1);
%   minzeta1(i)=v;
%   f = @(a) pp(a).*(qfunc(sqrt(SNR)*sinc(tau(i))+a))+(1-pp(a)).*(qfunc(sqrt(SNR)*sinc(tau(i))+a2(a)));
%   [x,v]=fminunc(f,mm(i)+.1);
%   minzeta2(i)=v;
%   gg = g(:,i);
%   MP(i) = sum(abs(gg+gg(end:-1:1)));
  %epsilon(i) = log(max([zeta1./(1-zeta2) ; (1-zeta2)./zeta1 ; zeta2./(1-zeta1) ; (1-zeta1)./zeta2]));
end
epsilon = log((1-max(zeta1,zeta2))./min(zeta1,zeta2));
% epsilon_bound = log((1-max(minzeta1,minzeta2))./min(minzeta1,minzeta2));
 error = p*zeta2+(1-p)*zeta1;
% 
% %plot(error,epsilon)
% BB = log(1+(1-2*qfunc(sinc(tau)))./qfunc(sinc(tau)+MP));
% maxs = qfunc(sinc(tau)+sqrt(MM))+qfunc(sinc(tau)-sqrt(MM));
% BB2 = (1-maxs)./(2*qfunc(sinc(tau))-maxs); 
% emp1 = qfunc(sqrt(SNR)*sinc(tau)-(2*p-1)*sum(g));
% emp2 = qfunc(sqrt(SNR)*sinc(tau)+(2*p-1)*sum(g));
%plot(tau,epsilon,'k-*',tau,log((1-emp1)./emp2),'k-s')
%plot((zeta1+zeta2)/2,epsilon,'r-o',(zeta1+zeta2)/2,log(2./(zeta1+zeta2)-1),'b')
%hold on
%plot(tau,minzeta1,'r-*',tau,minzeta2,'b-*')
%plot(tau,epsilon,'b',tau,log((1-emp1)./emp2),'r',tau,epsilon_bound,'g')
%plot(tau,zeta1+zeta2,'b',tau,LB,'r')
%plot(tau,epsilon,'b-s',tau,log((zeta2-LB+1)./zeta2),'r-s')
%plot(tau,zeta2)
hold on
plot(t0,epsilon)
%plot(epsilon,error)
%hold on
perr = 1./(1+exp(epsilon));
%plot(epsilon,perr,'r')
