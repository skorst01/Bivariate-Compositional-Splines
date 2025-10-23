%% Permutacni matice pro GCV
%
% input: R ... matrix of ZB-spline coefficients
%
% output: P ... permutation matrix

function [P] = mat_permut(R)
 
csR = R(:);
sizeR=size(R);
nrow=sizeR(1);
ncol=sizeR(2);

Z=R([1:nrow-1],[1:ncol-1]);
csZ=Z(:);
u=R(end,[1:ncol-1])';
v=R([1:nrow-1],end);

csR_P = [csZ;u;v];

ref = zeros(length(csR),length(csR_P));
size_ref=size(ref);
nrow_ref=size_ref(1);
ncol_ref=size_ref(2);

for i=1:nrow-1
    ref(i,i)=1;
end

pos=[(nrow:nrow:nrow*(ncol-1))',(ncol_ref-length(u)-length(v)+1:ncol_ref-length(v))'];

for i=1:length(pos)
    ref(pos(i),pos(i+length(pos)))=1;
end

ref(pos(end):ncol_ref,pos(end):ncol_ref)=eye(sizeR);

sum_row=[];

for i=1:nrow_ref
    sum_row=[sum_row;sum(ref(i,:))];
end

sum_col=sum(ref);

pos_row=[find(sum_row==0)];
pos_row=pos_row(1:length(pos_row)-1);
pos_2=[pos_row,find(sum_col==0)'];
 
for i=1:length(pos_2)
    ref(pos_2(i),pos_2(i+length(pos_2)))=1;
end
 
P=ref;

