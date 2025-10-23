%% clr transformation of the data
% transformes original data to clr data which fulfill condition for zero integral
%
% input:
%   y ... original data
%
% output:
%   z ... transformed data


%%
function z=clr(y)

prod=1;
z=[];
D=length(y);
for i=1:D
    prod=prod*y(i);
end
odm=prod.^(1/D);
for i=1:D
    z(i)=log(y(i)/odm);
end