function [siteDateMap,siteSegs,siteTrialPSTHS,rawSpikes,siteChannels,channelMap,...
    siteMasks,vMask,errors] = getAllSessions(params,singleOrAllUnits,domain,excludeRep)
%  assign parameters
drivePath = "S:\Lab\";
monkeys = ["Gilligan", "Skipper"];
badSession = arrayfun(@(d) datetime(d,'InputFormat','uuuu_MM_dd'),...
    ["2019_05_02","2019_05_13","2019_11_11","2021_03_11","2022_05_26","2022_06_13","2022_06_15","2022_06_16",...
    "2021_09_20","2022_06_22","2022_06_28","2022_07_11","2022_07_12","2023_05_10","2023_05_15","2023_05_22","2023_05_24","2023_05_30","2023_05_31",...
    "2023_06_01",datetime(2023,06,05,'Format','uuuu_MM_dd'):datetime(2023,08,02,'Format','uuuu_MM_dd'),"2023_08_15",datetime(2023,08,25,'Format','uuuu_MM_dd'):...
    datetime(2023,09,05,'Format','uuuu_MM_dd'),datetime(2023,09,13,'Format','uuuu_MM_dd'):datetime(2023,09,22,'Format','uuuu_MM_dd')]);
% PSTH parameters: bin sizes, smoothing kernel, seconds prior to zero
% alignment,seconds after zero alignment, alignment point(s) for each condition
conditions = cellstr(params.condNames);
siteDateMap = table();
allActivityMaps = containers.Map();
vMask = containers.Map();
allSegs = params.condSegMap.values;
[~,maxSegL]= max(cellfun(@length,allSegs));
maxSegL = allSegs{maxSegL};
for m = 1:length(monkeys)
    [monkeyTable, monkeyMask, monkeyActivityMaps] = getMonkeyInfo(drivePath,...
        monkeys(m),domain,true);
    siteDateMap = [siteDateMap; monkeyTable];
    allActivityMaps = [allActivityMaps; monkeyActivityMaps];
    vMask(monkeys(m)) = monkeyMask;
end
siteDateMap = siteDateMap(~arrayfun(@isempty, siteDateMap.Date),:);
% load info from all sites
numSites = height(siteDateMap);
[siteRep,siteSegs,siteChannels,siteTrialPSTHS,siteActiveInd,trialInfo,rawSpikes,channelMap] ...
    = deal(cell(1,numSites));
delete(gcp('nocreate'));
parpool('Processes'); 
parRun = size(gcp('nocreate'),1);
if(~parRun)
    hbar = waitbar(0, 'Processing...', 'Name',['Iterating ',num2str(numSites),' instances....']);
else
    hbar = parforProgress(numSites);
end
%%
errors = {};
parfor  i = 1:numSites
    currSession = siteDateMap(i,:);
    du = currSession.Date;
    if(strcmpi(currSession.Monkey,"Gilligan") & ~contains(char(du),'2022'))
        dateFormat = 'MM_dd_uuuu';
    else
        dateFormat = 'uuuu_MM_dd';
    end
    du.Format = dateFormat;
    currSession.Date = char(du);
    physDir = strcat(drivePath,currSession.Monkey,"\All Data\", currSession.Monkey,"_",...
        string(currSession.Date),"\Physiology\");
    delete(physDir+"*.cache");
    resDir = dir(physDir+"Results\");
    resDir = resDir(~ismember({resDir.name}, {'.', '..'}));
    if(~ismember(du,badSession))
        try
            if(any([resDir.isdir] & cellfun(@(n) startsWith(n,"Site"), {resDir.name})))
                resDir = dir(physDir+"Results\" + "Site_"+num2str(currSession.Site)+"\*.mat");
            end
            if(isempty(resDir))
                disp(['Parsing session: ',currSession.Date,'...']);
                Spike_SortRawData(currSession.Date,char(currSession.Monkey));
                resDir = dir(physDir+"Results\*.mat");
            end
            if(~isempty(resDir))
                firstChannel = load([strcat(resDir(1).folder,"\",resDir(1).name)]);
                if(any(cellfun(@(n) contains(n,wildcardPattern+("S"|"s")+"ort"),{dir(physDir).name})) && ...
                        (~isfield(firstChannel,'label') && ~any(contains(fieldnames(firstChannel,'-full'),'label'))))
                    disp(['Labeling session: ',currSession.Date,'...']);
                    labelSingleUnits(currSession.Date,char(currSession.Monkey));
                end
            end
            [spikes,times,weights,currTrials,sessionConds,channels,eventNames,~,chMap,allUnits] =...
                getAllTrials(resDir,singleOrAllUnits,true);
            if(~isempty(spikes))
                [currSeg,currTrialPSTHS,currActive,trialHists,alignedSpikes] = deal(repmat({[]},1,length(conditions)));
                numUnits = size(spikes,2);
                NaNGraspInd = repmat({false},size(currTrials,1),1);
                NaNGraspInd(ismember(currTrials(:,1),conditions)) = cellfun(@(s,t) sum(isnan(t))==1 & isnan(t(strcmp(params.condSegMap(s),"StartGrasp"))), ...
                    currTrials(ismember(currTrials(:,1),conditions),1),times(ismember(currTrials(:,1),conditions))','UniformOutput',false);
                successfulInds = cellfun(@(b) ~all(isnan(b)), times)';
                NaNGraspInd(cellfun(@isempty,NaNGraspInd)) = {false};
                successfulTrials = successfulInds | cell2mat(NaNGraspInd);
                currTrials = currTrials(successfulTrials,:);
                times = times(successfulTrials);
                spikes = cellfun(@(s) s(successfulTrials), spikes, 'UniformOutput', false);
                allSpikes = allUnits;
                for c = 1:length(conditions)
                    currCond = conditions{c};
                    condParamInd = cellfun(@(a) contains(a,conditions{c}),sessionConds);
                    condInds = cellfun(@(a) contains(a,conditions{c}),currTrials(:,1));
                    condWeights = weights(:, condParamInd);
                    monkeyImFile = strcat(currSession.Monkey,...
                        string(values(params.condAbbrev,{currCond})));
                    if(allActivityMaps.isKey(monkeyImFile))
                        condImgMap = values(allActivityMaps,{monkeyImFile});
                        currActive{c} = condImgMap{1}(fix(currSession.y), fix(currSession.x));
                    else
                        currActive{c} = [NaN, NaN];
                    end
                    % generate and smooth PSTHS  from current session
                    if(any(condInds) && ~isempty(allSpikes))
                        condEvents = eventNames(currCond);
                        condAlign = cellfun(@(a) find(strcmp(condEvents,a)),...
                            params.PSTHAlignments(currCond),'UniformOutput', false);
                        % {alignedPSTHS}{units,trials}
                        alignedSpikes{c} = cellfun(@(ap) cellfun(@(st) cellfun(@(t) ...
                            st-t(ap),times(condInds),'UniformOutput',false),...
                            allSpikes,'UniformOutput',false),condAlign,'UniformOutput',false);
                        alignedTimes = cellfun(@(ap) cell2mat(cellfun(@(t)[t(1:end-1)-t(ap), ...
                            NaN(1,length(condEvents)-length(t)),t(end)-t(ap)], times(condInds),...
                            'UniformOutput', false)'), condAlign, 'UniformOutput', false);
                        trialHists{c} = cellfun(@(l) cellfun(@(ac) cellfun(@(a) histcounts(vertcat(a(:)),...
                            params.bins(1)-params.sigmaSize/2:params.binSize:params.bins(end)+params.sigmaSize/2),...
                            ac,'UniformOutput',false),l,'UniformOutput',false),alignedSpikes{c},'UniformOutput', false);
                        %{alignedPSTHS}{units,trials}{bins}
                        smoothHists = cellfun(@(ac)  cellfun(@(a) cellfun(@(t) conv(t,gausswin(params.sigma)/...
                            sum(gausswin(params.sigma)),'valid')./(params.binSize),a,'UniformOutput',false),ac,'UniformOutput',false),...
                            trialHists{c},'UniformOutput',false);
                        %{alignedPSTHS}{units,bins,trials}
                        unitTrialPSTH = cellfun(@(s) ... %condWeights.*
                            reshape(cat(1,s{:}),length(s),1,[]),smoothHists,'UniformOutput', false);
                        for l=1:length(alignedTimes)
                            currAlignment = alignedTimes{l};
                            alignedTimes{l} =  NaN(size(alignedTimes{l},1),length(maxSegL));
                            alignedTimes{l}(:,cellfun(@(f) find(contains(maxSegL,f)), condEvents)) = currAlignment;
                        end
                        % aligned trial times for the session for each (1) PSTH
                        currSeg{c} = alignedTimes;
                        % PSTH(units X bins X trials) for each alignment
                        currTrialPSTHS{c} = cell2mat(cat(1,unitTrialPSTH{:}));
                    else
                        % pad stored info with empty arrays and NaN pad indicies for missing conditions
                        alignments = mode(cellfun(@length,params.PSTHAlignments.values));
                        currSeg{c} = repmat({NaN(size(params.condSegMap(currCond)))},1,alignments);
                        currTrialPSTHS{c} = repmat(NaN(numUnits,length(params.bins),1),1,alignments);
                        alignedSpikes{c} = repmat({NaN},numUnits,1,alignments);
                    end
                end
                % get current session joint label
                siteRep{i} = currSession.SiteRep{:};
                siteChannels{i} = channels;
                siteActiveInd{i} = currActive;
                channelMap{i} = chMap;
                trialInfo{i} = currTrials(cellfun(@(a) ismember(a,conditions),currTrials(:,1)),:);
                siteSegs{i} = currSeg;
                siteTrialPSTHS{i} = currTrialPSTHS;
                rawSpikes{i} = allSpikes;
            end
        catch ME
            errors{i} = {ME,[currSession.Date,'_Site',num2str(currSession.Site),'-Index-',num2str(i)]};
        end
    else
        disp(['Bad session: ', currSession.Date]);
    end
    if(parRun)
        send(hbar, i);
    else
        waitbar(i/numSites,hbar,['Processed ' num2str(i),' of ', num2str(numSites), ' instances.']);
    end
end
if(~parRun)
    close(hbar);
else
    delete(gcp('nocreate'));
end
%% remove sessions that had no trial information
nonEmptyInd = find(~cellfun(@(r)  isempty(r) | all(ismember(string(r),excludeRep)), siteRep));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
siteDateMap = siteDateMap(nonEmptyInd,:);
siteRep = vertcat(siteRep(nonEmptyInd));
siteSegs = num2cell(vertcat(siteSegs{nonEmptyInd}),1);
siteChannels = siteChannels(nonEmptyInd);
siteTrialPSTHS = num2cell(vertcat(siteTrialPSTHS{nonEmptyInd}),1);
siteActiveInd = num2cell(vertcat(siteActiveInd{nonEmptyInd}),1);
channelMap = channelMap(nonEmptyInd);
trialInfo = vertcat(trialInfo(nonEmptyInd));
rawSpikes = vertcat(rawSpikes(nonEmptyInd))';
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% voronoi tiles for each monkey
siteMasks = repmat({},1,height(siteDateMap));
for m = 1:length(monkeys)
    if(strcmp(monkeys(m),"Skipper"))
        mm = MotorMapping(50);
    else
        mm = MotorMapping(35);
    end
    mRefMask = vMask(monkeys(m));
    mRefMask = mRefMask{1};
    mMap = find(strcmp(siteDateMap.Monkey,monkeys(m)));
    if(~isempty(mMap))
        [verticies, vCells] = voronoin(fliplr([table2array(siteDateMap(mMap,["x","y"])); ...
            [0 size(mRefMask,2); size(mRefMask,1) 0; 0 0;size(mRefMask,1) size(mRefMask,2)]]));
        for i = 1:length(mMap)
            currSite = fix(siteDateMap{mMap(i),["x","y"]});
            tempCircle = zeros(size(mRefMask)+2*mm.tileBuffer);
            tempCircle((currSite(2)-mm.siteRadius+mm.tileBuffer):(currSite(2)+...
                mm.siteRadius+mm.tileBuffer),(currSite(1)-mm.siteRadius+mm.tileBuffer):...
                (currSite(1)+mm.siteRadius+mm.tileBuffer))= mm.poolCircle;
            tempCircle = tempCircle(mm.tileBuffer:end-(mm.tileBuffer+1),...
                mm.tileBuffer:end-(mm.tileBuffer+1));
            siteMasks{mMap(i)} = tempCircle & poly2mask(verticies(vCells{i},2),...
                verticies(vCells{i},1),size(tempCircle,1),size(tempCircle,2));
        end
    end
end
end