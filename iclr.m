%% inverse clr tranformation
% transformes clr data to iclr data which fulfill condition for unit integral
%
% input:
%   y ... clr data
%
% output:
%   iyy ... iclr data


%%
function iyy=iclr(y)

pom=0;
sum=0;
su=0;
for i=1:length(y)
    su=su+y(i);
end
% s=sum(y)
pom=exp(y);
for i=1:length(y)
    sum=sum+pom(i);
end
sum;
iyy=(1/sum).*pom;
sssum=0;
for i=1:length(y)
    sssum=sssum+iyy(i);
end