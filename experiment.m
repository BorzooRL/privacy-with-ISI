sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
%g = [1 -1/2 1/3 -1/4 1/5 -1/6 1/7 -1/8]';
N = 2;
tau = 0.4;
g = sinc([-N:-1 1:N]'+tau);
%p = 3/4;
aa= unique(perms([1 1 1 -1]),'rows');
RR = zeros(16,8);
k = 1;
for i = 1 : 4
for j = 1 : 4
RR(k,[1 3 5 7])=aa(i,:);
RR(k, [2 4 6 8])=aa(j,:);
k = k+1;
end
end
data = RR*g;
s = sum(g)
sort(data)