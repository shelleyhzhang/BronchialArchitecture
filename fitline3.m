function xzyl = fitline3(xyz)
%xyz is 3xn matrix, i.e. points is along 2nd dimension
% % Fake n-points in R3, n=4 in your case
% n = 10;
% a = randn(3,1);
% b = randn(3,1);
% t = rand(1,10);
% xyz = a + b.*t;
% xyz = xyz + 0.05*randn(size(xyz)); % size 3 x n
% Engine  
% %to weight points by their distance, but no need if equidistant
       
distWeight = [1 vecnorm(diff(xyz,1,2))];
% xyz0 = sum(xyz.*repmat(distWeight,3,1),2)/sum(distWeight);
xyz0 = mean(xyz,2);
A = xyz-xyz0;
[U,S,~] = svd(A);
d = U(:,1);
t = d'*A;
t1 = min(t);
t2 = max(t);
xzyl = xyz0 + [t1,t2].*d; % size 3x2
P1 = xyz(:,1)-xyz(:,end);
P2 = xzyl(:,1)-xzyl(:,2);
if abs(atan2d(norm(cross(P1,P2)),dot(P1,P2)))>90
    xzyl = fliplr(xzyl);
end
