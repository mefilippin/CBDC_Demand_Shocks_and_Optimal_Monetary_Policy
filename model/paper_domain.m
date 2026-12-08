function [valid,labels] = paper_domain(levels, data)
% Economic-domain screen in physical level coordinates.
names=data.physical_names; positive=~ismember(names,["In","d","U"]);
valid=levels(positive,:)>0 & isfinite(levels(positive,:));
labels=names(positive)+">0";
for variable=["s","xn","xm","xr","etta"]
    valid=[valid;levels(names==variable,:)<1]; labels=[labels;variable+"<1"]; %#ok<AGROW>
end
valid=[valid;levels(names=="In",:)+data.ss(names=="I")>0];
labels=[labels;"In+I_ss>0"];
end
