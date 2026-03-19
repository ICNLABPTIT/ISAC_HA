function y = clip01(x)
%CLIP01 Clip to [0,1].
y = min(max(x,0),1);
end
