function [r, normArrow] = circfit3(Xin,rigidTip,minRadius)
% minRadius is minimum radius that catheter can bend
% X is N by 3 matrix representing points along a curve in 3D
%https://www.mathworks.com/matlabcentral/answers/475212-circle-least-squares-fit-for-3d-data
% X=csvread('data.csv');
% XC = mean(X,1);
% Y=X-XC;
% [~,~,V]=svd(Y,0);
% Q = V(:,[1 2]); % basis of the plane
% Y=Y*Q;
% xc=Y(:,1);
% yc=Y(:,2);
% M=[xc.^2+yc.^2,-2*xc,-2*yc];
% % Fit ellipse through (xc,yc)
% P = M\ones(size(xc));
% a=P(1);
% P = P/a;
% r=sqrt(P(2)^2+P(3)^2+1/a); % radius
% xyzc = XC' + Q*P(2:3); % center
% theta = linspace(0,2*pi);
% c = xyzc + r*Q*[cos(theta); sin(theta)]; % fit circle
% close all
% plot3(X(:,1),X(:,2),X(:,3),'.');
% hold on
% plot3(c(1,:),c(2,:),c(3,:),'r','LineWidth', 2);
% axis equal
%%
X = fnplt(cscvn(Xin'),'r',2)'; %cubic spline fit to make denser points
XC = mean(X,1);
Y=X-XC;
[~,~,V]=svd(Y,0);
Q = V(:,[1 2]); % basis of the plane
Y=Y*Q;
xc=Y(:,1);
yc=Y(:,2);
M=[xc.^2+yc.^2,-2*xc,-2*yc];
% Fit ellipse through (xc,yc)
P = M\ones(size(xc)); %x = A\B solves the system of linear equations A*x = B. 
a=P(1);
P = P/a; 
r=sqrt(P(2)^2+P(3)^2+1/a); % radius
xyzc = XC' + Q*P(2:3); % center
vec0 = r*Q*[1;0]; % r*Q*[cos(theta); sin(theta)], theta=0
spanAngle1 = acos(dot(X(1,:)-xyzc',vec0')/norm(X(1,:)-xyzc')/norm(vec0'));
spanAngle2 = acos(dot(X(end,:)-xyzc',vec0')/norm(X(end,:)-xyzc')/norm(vec0'));
if norm(xyzc+0.5*r*Q*([cos(spanAngle1);sin(spanAngle1)]+[cos(spanAngle2);sin(spanAngle2)])-mean(X,1)')>r %if fitted arc center and tofit point center 
    %assuming both 1st and last dot are on the same side of the vec0 at theta=0
    spanAngle1 = -spanAngle1;
    spanAngle2 = -spanAngle2;
end
theta = linspace(spanAngle1,spanAngle2,length(Xin));
c = xyzc + r*Q*[cos(theta); sin(theta)]; % fit circle
%plot3(X(:,1),X(:,2),X(:,3),'.','MarkerSize',18);
%plot3(Xin(:,1),Xin(:,2),Xin(:,3),'.','MarkerSize',28);
%normArrow= c(:,end)+rigidTip*(c(:,end)-c(:,end-1));
normAngle = spanAngle2 + pi/2*sign(spanAngle2-spanAngle1);
normArrow = r*Q*[cos(normAngle); sin(normAngle)]; %assuming clockwise

%if abs(spanAngle2-spanAngle1)>150
%if median(vecnorm(c-Xin'))>r/3 %if not a good fit, average distance is more than 10% of radius
if norm(c(:,round(end/2))-mean(Xin,1)')>r/5 %if not a good fit, middle distance is more than 25%(?emperical) of radius
    %to linear fit points https://www.mathworks.com/matlabcentral/answers/78363-3d-line-of-best-fit
    xyzc = mean(Xin);
    t = linspace((Xin(1,:)-xyzc)/V(:,1)',(Xin(end,:)-xyzc)/V(:,1)',length(Xin));
    c = xyzc' + V(:,1)*t;
    r = Inf;
    normArrow = (c(:,end)-c(:,1));
end
normArrow = normArrow'/norm(normArrow); %make it unit length

%plot3(c(1,:),c(2,:),c(3,:),'r.-');
% plot3(xyzc(1),xyzc(2),xyzc(3),'b.','MarkerSize',50)
if r < minRadius
    plot3(c(1,:),c(2,:),c(3,:),'r.-');
    plot3(Xin(:,1),Xin(:,2),Xin(:,3),'.','MarkerSize',18);
    mArrow3(Xin(end,:),Xin(end,:)+10*normArrow,'stemWidth',0.1,'color','r');
    text(Xin(end,1)+10*normArrow(1),Xin(end,2)+10*normArrow(2),Xin(end,3)+10*normArrow(3), ['r=',num2str(r,'%.1f')],'color','r')
elseif r == Inf
    mArrow3(Xin(end,:),Xin(end,:)+10*normArrow,'stemWidth',0.1, 'color', 'k'); 
else
    mArrow3(Xin(end,:),Xin(end,:)+10*normArrow,'stemWidth',0.1,'color','b');
end


