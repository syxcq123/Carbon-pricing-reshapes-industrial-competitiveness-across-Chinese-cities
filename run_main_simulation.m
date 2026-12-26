% RUN_MAIN_SIMULATION  Estimate the effects of carbon pricing across China.
%   Run the 2017 multiregional input-output (MRIO) model at 0, 150, 200,
%   300 and 500 RMB/t CO2. Each of the 313 regions has 42 sectors.
%   The regions comprise 309 cities and four province-level regions.
%
%   Compare four successive model states to separate the contributions of
%   technology, final demand and trade reallocation to national CO2 reductions.
%   Export regional output, emissions and carbon cost per unit of value added
%   (CVA) for the 42 sectors and eight sector groups.
%
%   Set FULL_INPUT_DIR or run from the folder with the four inputs.
%   See LOAD_FULL_INPUTS for the fixed scenario order and file names.
%   See also SIMULATE_CARBON_PRICE, RUN_CITY_DECOMPOSITION.

clear; clc;

%% 1. Load the baseline and scenario multipliers
m = load_full_inputs();
num_scenarios = numel(m.prices);
sector_demand = sum(reshape(sum(m.F, 2), 42, 313), 2);

%% 2. Allocate result arrays and assign sectors to the eight groups
% Store the price, technology effect, demand effect, trade effect and total reduction.
decomp_total = zeros(num_scenarios, 5);

% The dimensions are region, sector and carbon-price scenario.
CO2_city_sector_full = zeros(313,42,num_scenarios);
X_city_sector_full   = zeros(313,42,num_scenarios);
CVA_city_sector_full = zeros(313,42,num_scenarios);

num_groups = 8;

CVA_city_sector_8_full = zeros(313,num_groups,num_scenarios);
carbon_cost_8_full     = zeros(313,num_groups,num_scenarios);
VA_8_full              = zeros(313,num_groups,num_scenarios);
X_city_sector_8_full   = zeros(313,num_groups,num_scenarios);
CO2_city_sector_8_full = zeros(313,num_groups,num_scenarios);

group_names = {
    'Agriculture'
    'Mining'
    'Light manufacturing'
    'Heavy manufacturing'
    'Equipment manufacturing'
    'Utility'
    'Construction'
    'Service'
};

% Each entry assigns one of the 42 MRIO sectors to a reporting group.
sector_group = [
    1  % S1       Agriculture
    2  % S2-S5    Mining
    2
    2
    2
    3  % S6-S10   Light manufacturing
    3
    3
    3
    3
    4  % S11-S15  Heavy manufacturing
    4
    4
    4
    4
    5  % S16-S22  Equipment manufacturing
    5
    5
    5
    5
    5
    5
    4  % S23-S24  Heavy manufacturing
    4
    6  % S25-S27  Utility
    6
    6
    7  % S28      Construction
    8  % S29-S42  Service
    8
    8
    8
    8
    8
    8
    8
    8
    8
    8
    8
    8
    8
];

%% 3. Decompose emission reductions at each carbon price
for s = 1:num_scenarios
    carbon_price = m.prices(s);

    fprintf('Simulating a carbon price of %d RMB/t CO2.\n', carbon_price);

    % Apply the same sector multipliers to all regions before trade reallocation.
    intensity_adjusted = m.intensity_base .* repmat(m.intensity_ratio(:,s), 313, 1);
    F_adjusted = m.F .* repmat(m.Final_change(:,s), 313, size(m.F,2));

    % E0 uses baseline intensity, final demand and sourcing at zero carbon price.
    [X0, ~, E0] = simulate_carbon_price( ...
        0, m.intensity_base, m.F, m.Z, m.L, m.EX, 0);

    % E1 changes emissions intensity while holding demand and sourcing fixed.
    [~, ~, E1] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, m.F, m.Z, m.L, m.EX, 0);

    % E2 also adjusts final demand, retaining the original sourcing shares.
    [X2, ~, E2] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, m.Z, m.L, m.EX, 0);

    % E3 also reallocates final and intermediate purchases across suppliers.
    [X3, CO23, E3] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, m.Z, m.L, m.EX, 1);

    % Sourcing reallocates output within each sector. Its national net change
    % must therefore equal that sector's change in aggregate final demand.
    delta_output = sum(reshape(X3 - X0, 42, 313), 2);
    delta_demand = sector_demand .* (m.Final_change(:,s) - 1);
    assert(all(abs(delta_output - delta_demand) < 1e-8 * max(abs(sector_demand), 1e4)), ...
           'Full scenario fails the sectoral demand balance at %d RMB/t.', carbon_price);

    % Figure 2d isolates the trade component at a fixed adjusted demand.
    % Allocate each net loss across destinations in proportion to net gains.
    if carbon_price == 500
        trade_change = reshape(X3 - X2, 42, 313)';
        net = sum(trade_change, 2);
        losses = max(-net, 0);
        gains = max(net, 0);
        assert(sum(gains) > 0 && abs(sum(net)) < 1e-8 * sum(gains), ...
               'Unbalanced regional transfers at 500 RMB/t.');
        transfers = losses * gains' / sum(gains);
    end

    % Differences between successive states give the three effects in Mt CO2.
    intensity_effect = E0 - E1;
    demand_effect    = E1 - E2;
    trade_effect     = E2 - E3;
    total_reduction  = E0 - E3;

    decomp_total(s,:) = [carbon_price, intensity_effect, demand_effect, trade_effect, total_reduction];

    % Reshape the E3 results into 313 regions by 42 sectors.
    X_matrix3   = reshape(X3,   [42,313])';
    CO2_matrix3 = reshape(CO23, [42,313])';

    CO2_city_sector_full(:,:,s) = CO2_matrix3;
    X_city_sector_full(:,:,s)   = X_matrix3;

    % Use the baseline Leontief inverse to calculate carbon costs.
    % The factor 100 converts Mt CO2 times RMB/t CO2 to units of 10,000 RMB.
    CO2_complete3 = m.L * CO23;
    delta_C3 = carbon_price * CO2_complete3 * 100;

    delta_C_matrix3 = reshape(delta_C3, [42,313])';
    VA_new3 = m.va_ratio .* X3;
    VA_new_matrix3 = reshape(VA_new3, [42,313])';

    % CVA is a ratio. Multiply by 100 to express it as a percentage.
    CVA_matrix3 = delta_C_matrix3 ./ VA_new_matrix3;
    CVA_matrix3(isnan(CVA_matrix3)) = 0;
    CVA_matrix3(isinf(CVA_matrix3)) = 0;

    CVA_city_sector_full(:,:,s) = CVA_matrix3;

    % Aggregate the 42 sectors into eight groups within each region.
    CVA_city_sector_8 = zeros(313,num_groups);
    carbon_cost_8     = zeros(313,num_groups);
    VA_8              = zeros(313,num_groups);
    X_city_sector_8   = zeros(313,num_groups);
    CO2_city_sector_8 = zeros(313,num_groups);

    for g = 1:num_groups
        idx_g = find(sector_group == g);

        X_city_sector_8(:,g) = sum(X_matrix3(:,idx_g), 2);
        CO2_city_sector_8(:,g) = sum(CO2_matrix3(:,idx_g), 2);

        % Compute group CVA from total carbon cost and total value added.
        carbon_cost_8(:,g) = sum(delta_C_matrix3(:,idx_g), 2);
        VA_8(:,g) = sum(VA_new_matrix3(:,idx_g), 2);
        CVA_city_sector_8(:,g) = carbon_cost_8(:,g) ./ VA_8(:,g);
    end

    CVA_city_sector_8(isnan(CVA_city_sector_8)) = 0;
    CVA_city_sector_8(isinf(CVA_city_sector_8)) = 0;

    CVA_city_sector_8_full(:,:,s) = CVA_city_sector_8;
    carbon_cost_8_full(:,:,s)     = carbon_cost_8;
    VA_8_full(:,:,s)              = VA_8;
    X_city_sector_8_full(:,:,s)   = X_city_sector_8;
    CO2_city_sector_8_full(:,:,s) = CO2_city_sector_8;
end

%% 4. Express each effect as a share of the total reduction
% Only columns 2 to 4 are percentages. Column 5 remains in Mt CO2.
decomp_share = decomp_total;
for s = 1:num_scenarios
    total_reduction = decomp_total(s,5);
    if abs(total_reduction) > 1e-12
        decomp_share(s,2:4) = decomp_total(s,2:4) / total_reduction * 100;
    else
        decomp_share(s,2:4) = 0;
    end
end

%% 5. Write the original 313-region arrays from the Full scenario
writematrix(decomp_total, fullfile(m.out, 'CO2_decomposition_by_carbon_price.csv'));
writematrix(decomp_share, fullfile(m.out, 'CO2_decomposition_share_by_carbon_price.csv'));
writematrix(trade_change, fullfile(m.out, 'delta_X_city_sector_trade_effect_CP_500.csv'));
writematrix(transfers, fullfile(m.out, 'industry_transfer_matrix_city_CP_500.csv'));

% Each file contains regions in the original order and one column per sector.
fields = {'X_city_sector_full', 'CO2_city_sector_full', 'CVA_city_sector_full', ...
          'X_city_sector_8', 'CO2_city_sector_8', 'CVA_city_sector_8', ...
          'carbon_cost_city_sector_8', 'VA_city_sector_8'};
arrays = {X_city_sector_full, CO2_city_sector_full, CVA_city_sector_full, ...
          X_city_sector_8_full, CO2_city_sector_8_full, CVA_city_sector_8_full, ...
          carbon_cost_8_full, VA_8_full};
for s = 1:num_scenarios
    for k = 1:numel(fields)
        file = sprintf('%s_%d.csv', fields{k}, m.prices(s));
        writematrix(arrays{k}(:,:,s), fullfile(m.out, file));
    end
end
T_group = table((1:num_groups)', group_names, 'VariableNames', {'GroupID','GroupName'});
writetable(T_group, fullfile(m.out, 'sector_8_group_names.csv'));

%% 6. Report all eight groups and the city-only sample
% Use the Full zero-price output and emissions as reference values.
rows = m.city_rows;
city_id = (1:numel(rows))';
baseline_X = sum(X_city_sector_full(rows,:,1), 2);
baseline_CO2 = sum(CO2_city_sector_full(rows,:,1), 2);
assert(all(baseline_X > 0), 'Nonpositive city output in the reference case.');
[region, group] = ndgrid(1:313, 1:num_groups);
[city, sector] = ndgrid(city_id, 1:42);
group_tables = cell(num_scenarios,1);
city_tables = cell(num_scenarios,1);
sector_tables = cell(num_scenarios-1,1);

for s = 1:num_scenarios
    cp = m.prices(s);
    values = cellfun(@(a) reshape(a(:,:,s), [], 1), arrays([4,5,7,8,6]), ...
                     'UniformOutput', false);
    group_tables{s} = table(repmat(cp,numel(region),1), region(:), group(:), ...
        group_names(group(:)), values{:}, 'VariableNames', ...
        {'CarbonPrice','CityID','GroupID','GroupName','Output','CO2','CarbonCost','VA','CVA'});

    % The following two files use compact IDs 1 to 309 in retained MRIO order.
    X = X_city_sector_full(rows,:,s);
    CVA = CVA_city_sector_full(rows,:,s);
    output = sum(X,2);
    CO2 = sum(CO2_city_sector_full(rows,:,s),2);
    VA = sum(VA_8_full(rows,:,s),2);
    assert(all(output > 0 & VA > 0), 'Nonpositive city output or value added.');
    city_cva = sum(carbon_cost_8_full(rows,:,s),2) ./ VA;
    city_tables{s} = table(repmat(cp,numel(rows),1), city_id, output, ...
        100*(output - baseline_X)./baseline_X, CO2, baseline_CO2 - CO2, city_cva, ...
        'VariableNames', {'CarbonPrice','CityID','Output','OutputChangePct', ...
                          'CO2','CO2Reduction','CVA'});
    if cp > 0
        share = X ./ output;
        scenario = repmat("CP_" + string(cp), numel(city), 1);
        sector_tables{s-1} = table(city(:), sector(:), X(:), share(:), CVA(:), scenario, ...
            'VariableNames', {'CityID','SectorID','X_Value','X_Share','CVA','Scenario'});
    end
end
writetable(vertcat(group_tables{:}), fullfile(m.out, 'CVA_city_sector_8_long_all_scenarios.csv'));
writetable(vertcat(city_tables{:}), fullfile(m.out, 'city_results_full_309.csv'));
writetable(vertcat(sector_tables{:}), fullfile(m.out, 'city_sector_three_indicators_full_309.csv'));
disp('Full simulation complete.');
