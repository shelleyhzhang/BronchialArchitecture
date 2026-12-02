function comPts = chopSeg(rigidTip,location,pts,dim)
% rigidTip length = 10mm
% location = 'b' beginning or 'e' ending
% dim is dimension for xyz
% pts are nx3 matrix
if ~exist('dim')
    dim = find(size(pts)~=3);
    if isempty(dim)
        error('need input for 3D vector dimension')
    elseif dim~=1
        pts = pts';
    end
end
ptDist = vecnorm(diff(pts)'); %diff of 1 and along dimension 1
if sum(ptDist)<=rigidTip
    comPts = pts;
    display('Less than 10mm')
else
    if location == 'b'
        comPts = pts(1:min(find(cumsum(ptDist)>rigidTip)),:);
    elseif location == 'e'
        %figure,plot(sum(ptDist)-cumsum(ptDist),'.')
        max(find((sum(ptDist)-cumsum(ptDist))>rigidTip));
        comPts = pts(max(1,max(find(sum(ptDist)-cumsum(ptDist)>rigidTip))-1):end,:);
    end
end
