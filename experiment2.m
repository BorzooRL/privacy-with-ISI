sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
%g = [1 -1/2 1/3 -1/4]';
N = 2;
tau = 0.3;
g = sinc([-N:-1 1:N]'+tau);
%g = ((-1).^([1:2*N]+1)./([1:2*N]))';
%g = (-1).^([1:2*N]'+1).*10.*(.2+rand(2*N,1));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
p = .8;
RR= dec2bin(0:2^(2*N)-1)-'0';
RR(find(RR==0))=-1;
DD = RR;
DD(find(DD==-1))=3;
%%%%%%%%%%%%%%%%%%



data = RR*g;
data2 = DD*g;
PP = zeros(1,2^(2*N));
for i = 1:2^(2*N)
PP(i) = (p)^(sum(RR(i,:)==1))*(1-p)^(sum(RR(i,:)==-1));
end
%figure
%bar(data,PP)
%hold on
x = [min(data):.1:max(data)];
%plot(x,max(PP)*qfunc(sinc(tau)+x),'r')
%grid on
s = sum(g)

zeta2 = PP*qfunc(sinc(tau)+data)
QQ = qfunc(sinc(tau)+(2*p-1)*s)
SS = [2*min(data):.01:2*max(data)];
v = zeros(size(SS));
v1 = v;
v2 = v;
vv = v;
vvv=v;
st = sum(abs(g+g(end:-1:1)));
stst = sum(g(N:2*N))+abs(sum(g(1:N-1)));
for i = 1 : length(SS)
v(i) = sum(PP(data<=SS(i)));
v2(i) = sum(PP(data>=-SS(i)-2*s));
v1(i) = sum(PP(data>=-SS(i)+2*st));
vv(i) = sum(PP(data2<=SS(i)));
vvv(i) = sum(PP(data>=-SS(i)+2*stst));
end
figure
%plot(SS,v,'b',SS,v2,'k',SS,v1,'r')
plot(SS,v,'b',SS,vv,'r',SS,v1,'g',SS,vvv,'k')
%sort(data)'
%%%%% adding noise
datanew = data + randn(size(data));
SS = [2*min(datanew):.01:2*max(datanew)];
v = zeros(size(SS));
for i = 1 : length(SS)
v(i) = sum(PP(datanew<=SS(i)));
end
figure
%plot(SS,v,'b',SS,v2,'k',SS,v1,'r')
plot(SS,v,'b')
%%%%%%%%%%%%%%%%%%%%%%
t = [-100 : .1 : 100];
mg=PP*exp(kron(t,data));
mg2=PP*exp(kron(t,data2));
figure
plot(t,log(mg)./t,'b',t,log(mg2)./t,'r')