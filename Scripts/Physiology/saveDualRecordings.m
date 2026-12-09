sessionDate = '2023_08_17';% 2023_06_02, 2023_08_04
siteNum = 302;% 244, 290
sortDir = 'C:\Users\ngc14\Desktop\TODO-Spike_Sort\Skipper\resorted\';
NEVName = [sortDir,'Skipper_',sessionDate,'_0001-01.nev'];
NSxName = [sortDir,'Skipper_',sessionDate,'_0001.ns5'];
if(~exist(NSxName,'file'))
    copyfile(['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\Skipper_',sessionDate,'_0001.ns5'],sortDir);
end
NEV = openNEV(NEVName, 'nosave', 'nomat');
NSx = openNSx(NSxName, 'noread');
NSx.ElectrodesInfo = NSx.ElectrodesInfo(~cellfun(@isempty, {NSx.ElectrodesInfo.ConnectorBank}));
fe = unique([NEV.ElectrodesInfo.ConnectorBank]);
%%
for f = 1:length(fe)
    %% ---------------- NS5 ----------------
    keepChannels = arrayfun(@(c) char(c+65),[NSx.ElectrodesInfo.ConnectorBank])==fe(f);
    splitNSx = openNSx(NSxName, 'read', sprintf('c:%d:%d', find(keepChannels,1,'first'), find(keepChannels,1,'last')));
    splitNSx.MetaTags.ChannelCount = numel(splitNSx.MetaTags.ChannelID);
    newNSx = replace(NSxName,'.ns5',['_Site_',num2str(siteNum+(f-1)),'.ns5']);
    saveNSx(splitNSx, newNSx);
    clear splitNSx;
    %% ---------------- NEV ----------------
    splitNEV = NEV;
    splitNEV.ElectrodesInfo = splitNEV.ElectrodesInfo(~cellfun(@isempty,{NEV.ElectrodesInfo.ConnectorBank}));
    unwantedChannels = setdiff([splitNEV.ElectrodesInfo.ElectrodeID], ...
        [splitNEV.ElectrodesInfo([splitNEV.ElectrodesInfo.ConnectorBank]==fe(f)).ElectrodeID]);
    % remove unwantedChannel data
    splitNEV.ElectrodesInfo(ismember([splitNEV.ElectrodesInfo.ElectrodeID],unwantedChannels)) = [];
    splitNEV.MetaTags.ChannelID = [splitNEV.ElectrodesInfo.ElectrodeID];
    badSpk = ismember(splitNEV.Data.Spikes.Electrode, unwantedChannels);
    splitNEV.Data.Spikes.Waveform(:,badSpk) = [];
    splitNEV.Data.Spikes.Unit(badSpk) = [];
    splitNEV.Data.Spikes.TimeStamp(badSpk) = [];
    splitNEV.Data.Spikes.Electrode(badSpk) = [];
    [~,si] = sort(splitNEV.Data.Spikes.TimeStamp);
    splitNEV.Data.Spikes.Waveform = splitNEV.Data.Spikes.Waveform(:,si);
    splitNEV.Data.Spikes.Unit = splitNEV.Data.Spikes.Unit(si);
    splitNEV.Data.Spikes.TimeStamp = splitNEV.Data.Spikes.TimeStamp(si);
    splitNEV.Data.Spikes.Electrode = splitNEV.Data.Spikes.Electrode(si);
    fields = fieldnames(splitNEV.Data);
    splitNEV.MetaTags.PacketCount = sum(structfun(@(a) numel(a.TimeStamp),rmfield(splitNEV.Data,fields(structfun(@isempty,splitNEV.Data)))));
    newFile = replace(NEVName,'-01.nev',['_Site_',num2str(siteNum+(f-1)),'-sorted.nev']);
    saveNEV(splitNEV,newFile);
    movefile(newFile,['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\']);
    Spike_SortRawData(sessionDate,'Skipper');
    labelSingleUnits(sessionDate,'Skipper');
    movefile(['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\Results\*.mat'],...
       ['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\Results\Site_',num2str(siteNum+(f-1))]);
    movefile(newNSx,['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\']);
    clear badSpk splitNEV badSpk;
end
fclose('all');