conditions = ["Extra Small Sphere", "Large Sphere", "Photocell"];
params = PhysRecording(conditions,.01,.15,-10,6,containers.Map(conditions,repmat({"StartReach"},1,length(conditions))));
taskAlign = containers.Map(conditions,{{["GoSignal" "StartHold"]},{["GoSignal","StartHold"]},...
    {["GoSignal","StartHold"]}});
allSegs = params.condSegMap.values;
winSz = .2; pVal=0.05;
taskWindow =repmat({{[winSz, 0]}},1,length(conditions));
savePath = "S:\Lab\ngc14\Working\M1_PMd\Videos\";

phaseNames = categorical(["Go","Go", "Reach", "Hold","Withdraw"],'Ordinal',true);
phaseWindows = repmat({{[-.5,-.5+winSz],[0, winSz],[-winSz*(3/4),winSz*(1/4)],...
    [-winSz*(5/4), -winSz*(1/4)],[-winSz*(1/4),winSz*(3/4)]}},1,length(conditions));
phaseWindows{strcmp(conditions,"Photocell")}{phaseNames=="Hold"}= [-winSz/2 0];
condPhaseAlign = containers.Map(conditions,cellfun(@(s) arrayfun(@(p) s(max(1,find(~contains(s,"Replace") & contains(s,string(p))))), ...
    phaseNames,'Uniformoutput',false),allSegs,'UniformOutput',false));
[~,maxSegL]= max(cellfun(@length,allSegs));
maxSegL = allSegs{maxSegL};

[siteDateMap, siteSegs, siteTrialPSTHS, ~, siteChannels, chMaps,~,~,errs]=...
    getAllSessions(params,"Single",["M1","PMd"],"");
%% unit somatotopy and channel number
monkeys = unique(siteDateMap.Monkey);
g = @(x,y,c)GetPointLineDistance(x,y,c(1),c(2),c(3),c(4));
allLocations = [siteDateMap.x,siteDateMap.y];
siteRep =cellfun(@(r,t) r(find(t==min(t+(double(ismember(r,"Face"))*100)),1)),siteDateMap.SiteRep,siteDateMap.Thresh,'UniformOutput', false);
siteRep(cellfun(@isempty,siteRep)) = {"Face"};
siteRep = cell2mat(siteRep);
chUnitMap = cellfun(@(m) m{end},chMaps,'UniformOutput',false);
sumSegs = cellfun(@(c) cellfun(@(n) cat(3,n{:}), c, 'UniformOutput',false), siteSegs,'UniformOutput',false);
for c = 1:length(sumSegs)
    nanSegs = find(sum(isnan(cell2mat(sumSegs{c})),[1,3])-(length(size(sumSegs{c}{1})) * sum(all(isnan(cell2mat(sumSegs{c})),[2 3])))...
        >prod(size(cell2mat(sumSegs{c}),[1,3]))/2 & [true(1,length(maxSegL)-1) 0]);
    for a = 1:length(nanSegs)
        for d = 1:length(sumSegs{c})
            nextSeg = intersect(setdiff(1:size(sumSegs{c}{d},2),nanSegs),nanSegs(a)+1:size(sumSegs{c}{d},2));
            sumSegs{c}{d}(:,nanSegs(a)) = sumSegs{c}{d}(:,nextSeg(1));
        end
    end
end
allCondCue = cellfun(@(c) cellfun(@(a) cellfun(@(t) findBins(t(:,contains(maxSegL,"StartTrial"))+1,params.bins),a,'UniformOutput',false),...
    c),siteSegs,'UniformOutput',false);
normBaseline = cellfun(@(p,t) cellfun(@(a,n) permute(cell2mat(cellfun(@(o,m) mean(o(:,max(1,m):(max(1,m)+(2/params.binSize))),2,'omitnan'),...
    squeeze(num2cell(a,[1,2])),num2cell(n),'UniformOutput',false)'),[1 3 2]),p,t,'UniformOutput',false),siteTrialPSTHS,allCondCue,"UniformOutput",false);
normPSTH = cellfun(@(cp,nb) cellfun(@(p,b) mean(p,3,'omitnan')./mean(max(1,b),3,'omitnan'),cp,nb,'UniformOutput',false),siteTrialPSTHS,normBaseline,'Uniformoutput', false);
sSegs = cellfun(@(c)cellfun(@(s) {s},c,'UniformOutput',false),sumSegs,'UniformOutput',false);
[taskBaseline,taskFR] = calculatePhases(params,taskAlign,taskWindow,sSegs,siteTrialPSTHS,false,true);
[~,tUnits] = cellfun(@(tb,tc) cellfun(@(b,cn) ttestTrials(b,cn,1,true,pVal),tb,tc,'UniformOutput',false),taskBaseline,taskFR,'UniformOutput', false);
[~,phaseFR] = calculatePhases(params,condPhaseAlign,phaseWindows,sSegs,siteTrialPSTHS,false,true);
[~,avgPhase] = calculatePhases(params,condPhaseAlign,phaseWindows,sSegs,normPSTH,false,false);
rAUC = cellfun(@(c) cellfun(@(a) a{1}{:,contains(string(phaseNames),"Reach")},c,'UniformOutput',false), phaseFR, 'UniformOutput',false);
gAUC = cellfun(@(c) cellfun(@(a) a{1}{:,contains(string(phaseNames),"Hold")},c,'UniformOutput',false), phaseFR, 'UniformOutput',false);
[gsubr,rgInds] = cellfun(@(cr,cg) cellfun(@(r,g) ttestTrials({{r}},{{g}},1,true,0.05),cr,cg,'UniformOutput',false),rAUC,gAUC, 'UniformOutput',false);
gsubr = cellfun(@(c) cellfun(@(v) mean([v{:}],2,'omitnan'), c, 'UniformOutput',false),gsubr,'UniformOutput',false);
typeUnits = cellfun(@(rg,v,t) sum(cumprod([cell2mat(rg)==1 & cell2mat(t)==1 & cell2mat(v)<0, cell2mat(rg)==1 & cell2mat(t)==1 & cell2mat(v)>0, ...
    cell2mat(rg)==0 & cell2mat(t)==1] ==0,2),2)+1, rgInds,gsubr,tUnits, 'UniformOutput', false);
for t = 1:length(typeUnits)
    typeUnits{t}(typeUnits{t}>3) = 0;
end
siteMasks = dictionary;
vMask = dictionary;
siteStart = 0;
for m = 1:length(monkeys)
    [~, monkeyMask, ~] = getMonkeyInfo("S:\Lab\",string(monkeys(m)),"M1",true);
    vMask(monkeys(m)) = {monkeyMask};
    vMask{monkeys(m)}{1} = im2double(rgb2gray(imread("S:\Lab\"+monkeys(m)+"\Mapping\mask_outline.png")));
    if(monkeys(m)=="Skipper")
        mm = MotorMapping(55);
    else
        mm = MotorMapping(35);
    end
    mRefMask = vMask{monkeys(m)}{1};
    mMap = find(strcmp(siteDateMap.Monkey,monkeys(m)));
    [verticies, vCells] = voronoin(fliplr([fix(allLocations(mMap,:)); [0 size(mRefMask,2); ...
        size(mRefMask,1) 0; 0 0;size(mRefMask,1) size(mRefMask,2)]]));
    for i = 1:length(mMap)
        currSite = fix(allLocations(mMap(i),:));
        tempCircle = zeros(size(mRefMask)+2*mm.tileBuffer);
        tempCircle((currSite(2)-mm.siteRadius+mm.tileBuffer):(currSite(2)+...
            mm.siteRadius+mm.tileBuffer),(currSite(1)-mm.siteRadius+mm.tileBuffer):...
            (currSite(1)+mm.siteRadius+mm.tileBuffer))= mm.poolCircle;
        tempCircle = tempCircle(mm.tileBuffer:end-(mm.tileBuffer+1),...
            mm.tileBuffer:end-(mm.tileBuffer+1));
        siteMasks{siteStart+i} = tempCircle & poly2mask(verticies(vCells{i},2),...
            verticies(vCells{i},1),size(tempCircle,1),size(tempCircle,2));
    end
    siteStart = length(siteMasks.keys);
end
tUnits = cellfun(@cell2mat,tUnits, 'UniformOutput',false);
site2Units = mapSites2Units(cellfun(@length,siteChannels),1:height(siteDateMap));
monkey2Units = mapSites2Units(cellfun(@length,siteChannels)',siteDateMap.Monkey);
domain2Units = mapSites2Units(cellfun(@length,siteChannels)',cell2mat(siteDateMap.Domain));
avgUnitPSTHS = cellfun(@(c) cell2mat(cellfun(@(m) mean(m,3,'omitnan'),c,'UniformOutput',false)), siteTrialPSTHS, 'UniformOutput',false);
%% sig units over time
winSz = 5*params.binSize;
testWindow = -3:winSz:4;
domains = unique(cell2mat(siteDateMap{:,'Domain'}));
timeUnits = cell(length(testWindow)-1,length(conditions));
figure(); colororder([1 0 0; 1 .7 0; 0 0 1;]); ls = {'-','--'}; hold on;
for d = 1:length(domains)
    sInds = strcmp(cell2mat(siteDateMap{:,'Domain'}),domains(d));
    segD = cellfun(@(s) s(sInds), sSegs, 'UniformOutput',false);
    siteTrialPSTHD = cellfun(@(s) s(sInds), siteTrialPSTHS, 'UniformOutput',false);
    for wi = 1:length(testWindow)-1
        [~,wiFR] = calculatePhases(params,containers.Map({'Extra Small Sphere','Large Sphere', 'Photocell'}, num2cell(params.PSTHAlignments.values)),...
            repmat({{[testWindow(wi),testWindow(wi+1)]}},length(conditions),1),segD, siteTrialPSTHD,false,true);
        [~,timeUnits(wi,:)] = cellfun(@(tb,tc) cellfun(@(b,cn) ttestTrials(b,cn,1,true,pVal),tb(sInds),tc,'UniformOutput',false),taskBaseline, wiFR, 'UniformOutput',false);
    end
    timeUnits = cell2mat(reshape(cellfun(@cell2mat,timeUnits,'UniformOutput',false)',1,size(timeUnits,2),[]));
    plot(testWindow(1:end-1),squeeze(sum(timeUnits,1))'./size(timeUnits,1),'LineWidth',2,'LineStyle',ls{d});
    timeUnits = cell(length(testWindow)-1,length(conditions));
    if(d==1)
        legend(conditions,'AutoUpdate','off');
        sTimes = mean(cell2mat(vertcat(sumSegs{:})),1,'omitnan');
        arrayfun(@(p) plot([p,p],[0 1],'k--'), sTimes(isbetween(sTimes,testWindow(1),testWindow(end))));
    end
end
%% psths
% tUnit = repmat({allLocations(:,1).*ImagingParameters.px2mm > 9.5},length(conditions),1); %<8 >9.5
% tUnit = repmat({cell2mat(siteChannels)'>16},length(conditions),1);
% tUnit = cellfun(@(t) cell2mat(t),tUnits,'UniformOutput',false);
% tUnit = cellfun(@(t) t==3,typeUnits,'UniformOutput',false);
tUnit = cellfun(@(t) strcmp(monkey2Units,"Skipper") & strcmp(domain2Units,"PMd") & t, tUnits,'UniformOutput',false);
siteInds = strcmp(siteDateMap{:,'Monkey'},"Skipper") & strcmp(cell2mat(siteDateMap{:,"Domain"}),"PMd");
figure()
tiledlayout(1,2)
clrs = [1 0 0; .8 .5 0; 0 0 .8; .6 .6 .6];
for t = 1:2
    if(t==1)
        plotPSTH = cellfun(@(v) vertcat(v{:}), normPSTH,'UniformOutput',false);
        titleName = "Baseline Normalized: [TrialInitiate to +2s]";
        yL = 3;
    elseif(t==2)
        plotPSTH = avgUnitPSTHS;
        titleName = "Non-normalized";
        yL = 6+(21*double(t==2));
    elseif(t==3)

    end
    % titleName = titleName + " Non- selective: " + num2str(cellfun(@(t) sum(t==3)./length(t),typeUnits),2);
    nexttile(); hold on;  
    for c = 1:length(conditions)
        shadedErrorBar(params.bins,plotPSTH{c}(tUnit{c}>0,:),{@(m) mean(m,1,'omitnan'), @(s) std(s,0,1,'omitnan')/sqrt(size(s,1))},'lineProps',{'Color',clrs(c,:),'LineWidth',2})
        title(titleName);xlim([min(params.bins),max(params.bins)]);yL = max(yL,1+max(mean(plotPSTH{c},1,'omitnan')+3*(...
            std(plotPSTH{c},0,1,'omitnan')/sqrt(size(plotPSTH{c},1))),[],'all')); xlim([-2,3]);
    end
    l = get(gca,'Children'); ylim([0 yL]);
    legend(flipud(l(strcmp(get(l,'Type'),'line'))),params.condNames,'AutoUpdate','off');
    arrayfun(@(p) plot([p,p],[0 yL], 'Color','k','LineStyle','--'),mean(cell2mat(cellfun(@(c) cell2mat(c(siteInds)),sumSegs,'UniformOutput',false)'),1,'omitnan'));
end
%% spatial maps
frames=-5:.025:4;
condWind = containers.Map(conditions,repmat({repmat({"StartReach"},1,length(frames))},1,length(conditions)));
winds = repmat({arrayfun(@(f) [f,f+.05],frames,'UniformOutput',false)},1,length(conditions));
[~,tFR] = calculatePhases(params,condWind,winds,sSegs,normPSTH,false,false);
normSub = cellfun(@(s,b)cellfun(@(t,n) sqrt(t)-sqrt(n), s, b, 'Uniformoutput', false), siteTrialPSTHS, normBaseline, 'UniformOutput',false);
maxNTrials = max(cellfun(@(c) max(cellfun(@(s) size(s,3), c)), normSub));
%[GT, NO] = deal(cell(length(domain2Units),1));% LO = cell(length(domain2Units),length(conditions));
%for d = 1:length(domains)
    domainGT = cellfun(@(g) mean(cat(3,g{:}),3,'omitnan'),num2cell([normSub{:}],2),'UniformOutput',false);
    GT = num2cell(vertcat(domainGT{:}),2);
    domainNorm = cellfun(@(c)cellfun(@(s) resize(s,[size(s,1),size(s,2),maxNTrials],'FillValue',NaN),c,'UniformOutput',false),normSub,'UniformOutput',false);
    domainNorm = cellfun(@(c) num2cell(cat(1,c{:}),[2 3]), domainNorm, 'UniformOutput',false);
    LO = cellfun(@(c) cellfun(@(g,a) mean(g-a,3,'omitnan'), c, GT, 'UniformOutput',false), domainNorm,'UniformOutput',false);
    NO = cellfun(@(c,l) cellfun(@(t,g,n) t-(g+n), c,l,GT, 'UniformOutput',false),domainNorm, LO, 'UniformOutput',false);
%end
%%
monk = "Skipper";
cSteps = 253;
%cMap = [flipud([repmat(linspace(.9,0,cSteps/2)',1,2), ones(cSteps/2,1)]);[ones(cSteps/2,1), repmat(linspace(.9,0,cSteps/2)',1,2)]];
cMap = [.85,.85,.85; colormap(parula(cSteps)); 1,1,1; .3,.3,.3];
ui = strcmp(monkey2Units,monk) & site2Units~=219 & any(horzcat(tUnits{:}),2);% & tUnits{c}==1;
%W = cellfun(@(c) cell2mat(vertcat(c{:})),cellfun(@(c) cellfun(@(s) s{1},c,'UniformOutput',false), tFR, 'UniformOutput',false),'UniformOutput',false);
W = {squeeze(mean(cell2mat(reshape(cellfun(@(m) vertcat(m{:}),LO,'UniformOutput',false),[ones(1,ndims(currM{1})),length(currM)])).^2,[3],'omitnan'))};
W = {vertcat(GT{:}).^2};
FRMapFig = cell(length(frames),length(conditions));
for c = 1:length(W)
    v = VideoWriter(savePath+"Variance\"+monk+"_GT.avi","Indexed AVI");
    v.Colormap = cMap;
    v.FrameRate = 10; 
    open(v);
    for m = 1:length(frames)
        wVals = mean(W{c}(:,colon(findBins(winds{c}{m}(1),params.bins),findBins(winds{c}{m}(2),params.bins))),2,'omitnan');
        [spVals,si,~] = groupsummary(wVals(ui),site2Units(ui),'mean');%./sum(cell2mat(vertcat(tUnits{c}))./cell2mat(vertcat(tUnits{c})),'omitnan');
        for d = 1:length(domains)
            spVals(ismember(cell2mat(siteDateMap{si,'Domain'}),domains{d})) = (spVals(ismember(cell2mat(siteDateMap{si,'Domain'}),...
                domains{d})))./(max(mean(W{c}(ismember(domain2Units(ui),domains{d}),:),1,'omitnan')));%(max(mean(W{c},2,'omitnan')))
        end
        [FRMapFig{m,c},ogCM] = mapUnitVals(vMask{monk}{1},siteMasks(si),spVals,~unique(site2Units(strcmp(monkey2Units,monk) & site2Units~=siteDateMap{219,'Site'})),...
            false,cSteps,[0 1]);
        hold on; axis ij;
        beginCrop = find(any(~all(FRMapFig{m,c}==ones(1,1,3),3),1),1,'first');
        FRMapFig{m,c} = insertText(FRMapFig{m,c}, [(size(FRMapFig{m,c},2)-beginCrop)/2,size(FRMapFig{m,c},1)-100], ...
            [strjoin(arrayfun(@num2str,winds{c}{m},'UniformOutput',false),'-'),'s to/from Reach onset'],FontSize=24, TextColor='black', TextBoxColor='white');
        FRMapFig{m,c} = FRMapFig{m,c}(:,beginCrop:find(any(~all(FRMapFig{m,c}==ones(1,1,3),3),1),1,'last'),:);
        FRMapFig{m,c} = rgb2ind(FRMapFig{m,c},ogCM);
        FRMapFig{m,c} = ind2rgb(FRMapFig{m,c},cMap(1+all(ogCM(1,:)~=cMap(1,:)):end,:));
        writeVideo(v,uint8(rgb2ind([FRMapFig{m,c},flipud(repmat(permute(parula(size(FRMapFig{m,c},1)),[1,3,2]),1,10,1))],cMap)));
        %bnds = arrayfun(@(b) bwboundaries(siteMasks{b}), (uv(isnan(spVals))), 'UniformOutput',false);
        %cellfun(@(tr) plot(tr{1}(:,2)-beginCrop, tr{1}(:,1), 'LineStyle','--', 'LineWidth',.5,'Color','k'),bnds,'UniformOutput',false);
    end
    close(v);
end
% cb = colorbar;
% cb.Location = 'south';
% cb.Ticks = linspace(cb.Limits(1),cb.Limits(end),6);
% cb.TickLabels = arrayfun(@num2str,linspace(cLim(1),cLim(end),6),'UniformOutput',false);
%% peak FRs
dm = unique(cell2mat(siteDateMap.Domain));
bins = -2:params.binSize:2;
for c = 1:length(conditions)
    figure();
    tiledlayout(1,length(dm));
    for d = 1:length(dm)
        nexttile(); hold on; title(conditions(c)+"-"+dm(d)); colormap('jet'); axis ij; xlim([1,length(bins)]);
        dInd = strcmp(cell2mat(siteDateMap.Domain),dm(d));
        unitNormPSTHS = cell2mat(cellfun(@(u) cell2mat(u(dInd))./max(cell2mat(u(dInd)),[],2), normPSTH(c),'UniformOutput', false)');
        [~,sortVals] = max(unitNormPSTHS(:,findBins(bins,params.bins)),[],2);
        [~,sv]= sort(params.bins(sortVals));
        imagesc(unitNormPSTHS(sv,findBins(bins,params.bins)));
        arrayfun(@(p) plot([p,p],[0 size(unitNormPSTHS,1)], 'k--','LineWidth',2), findBins(mean(cell2mat(sumSegs{c}),1,'omitnan'),bins));
        xticks(findBins(bins(1):.5:bins(end),bins));
        xticklabels(arrayfun(@(a) bins(a),xticks,'UniformOutput',false));
        ylim([sum(all(isnan(unitNormPSTHS(:,findBins(bins,params.bins))),2)),sum(cellfun(@length,siteChannels(dInd)))]);
        yl=ylim;
        yticks([min(yl):100:max(yl)]);
        yticklabels([0:100:length(yticks)*100]);
    end
    saveFigures(gcf,savePath,"Heatmap-"+conditions(c),[]);
end