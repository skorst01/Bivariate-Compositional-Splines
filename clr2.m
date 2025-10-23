%% clr transformation for bivariate data 
%% Toulouse 1.7.2022

function Fc=clr2(F)

%% kod od Karla a Ivy
% fc=rep(1,length(x_axis))%*%t(rep(1,length(y))) #rozmery matice funkcnich hodnot
% 
% #clr function values
% for(i in 1:length(x_axis)){
%   for(j in 1:length(y_axis)){
%     fc[i,j]=log(fun_values[i,j])/(length(x_axis)*length(y_axis))-sum(log(fun_values))/(length(x_axis)*length(y_axis))^2 #clr transformation
%   }
% }

% prod = 1;
Fc = [];
[m,n] = size(F);
LF = log(F);

for i = 1:m
    for  j = 1:  n
        % Fc(i,j) = log(F(i,j))./(m * n ) - sum(sum(LF))./(m *n )^2;
        Fc(i,j) = log(F(i,j)) - sum(sum(LF))./(m *n );
    end
end
