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
%   Run from the folder containing the MAT file and three input workbooks.
%   See also SIMULATE_CARBON_PRICE, RUN_CITY_DECOMPOSITION.

clear; clc;

%% 1. Load the 2017 MRIO table and direct CO2 emissions
load('China city MRIO_2017.mat');
% Each row contains 42 sectors for one region. Stack sectors within regions.
CO2 = xlsread('data_input.xlsx','CO2_2017');
CO2_2 = reshape(CO2', [42*313,1]);

F_17  = MRIO.F;
Z_17  = MRIO.Z;
EX_17 = MRIO.Export;
VA_17 = MRIO.VA(5,1:13146)';

X_17 = sum(F_17,2) + sum(Z_17,2) + EX_17;

% Form the technical coefficients and the baseline Leontief inverse.
A_17 = Z_17 ./ X_17';
A_17(isnan(A_17)) = 0;
A_17(isinf(A_17)) = 0;
L_17 = inv(eye(size(A_17)) - A_17);

% The 42 rows follow MRIO sector order. Columns follow carbon_price_list.
Final_change = xlsread("F_change_by_carbonprice.xlsx");

% Baseline direct emissions intensity in Mt CO2 per 10,000 RMB of output.
intensity_base = CO2_2 ./ X_17;
intensity_base(isnan(intensity_base)) = 0;
intensity_base(isinf(intensity_base)) = 0;

% Keep the baseline value-added share of output for each region and sector.
va_ratio = VA_17 ./ X_17;
va_ratio(isnan(va_ratio)) = 0;
va_ratio(isinf(va_ratio)) = 0;

%% 2. Convert intensity reductions to multipliers
% Read percentage reductions for 150, 200, 300 and 500 RMB/t CO2 in order.
[~, ~, raw] = xlsread('intensity change2.xlsx');
intensity_percent = cell2mat(raw(2:end,2:5));
intensity_ratio = 1 - intensity_percent / 100;
% Prepend a multiplier of one for the zero-price baseline.
intensity_ratio = [ones(42,1), intensity_ratio];

%% 3. Set carbon prices in RMB per tonne of CO2
carbon_price_list = [0, 150, 200, 300, 500];
num_scenarios = length(carbon_price_list);

%% 4. Allocate result arrays and assign sectors to the eight groups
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

%% 5. Decompose emission reductions at each carbon price
for s = 1:num_scenarios
    carbon_price = carbon_price_list(s);

    fprintf('Simulating a carbon price of %d RMB/t CO2.\n', carbon_price);

    % Apply the same sector multipliers to all regions before trade reallocation.
    intensity_adjusted = intensity_base .* repmat(intensity_ratio(:,s), 313, 1);
    F_adjusted = F_17 .* repmat(Final_change(:,s), 313, size(F_17,2));

    % E0 uses baseline intensity, final demand and sourcing at zero carbon price.
    [X0, CO20, E0, ~, ~, ~, ~, ~] = simulate_carbon_price( ...
        0, intensity_base, F_17, Z_17, L_17, EX_17, 0);

    % E1 changes emissions intensity while holding demand and sourcing fixed.
    [X1, CO21, E1, ~, ~, ~, ~, ~] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_17, Z_17, L_17, EX_17, 0);

    % E2 also adjusts final demand, retaining the original sourcing shares.
    [X2, CO22, E2, ~, ~, ~, ~, ~] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, Z_17, L_17, EX_17, 0);

    % E3 also reallocates final and intermediate purchases across suppliers.
    [X3, CO23, E3, P3, F2_3, Z3, CF3, price_ratio3] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, Z_17, L_17, EX_17, 1);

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
    CO2_complete3 = L_17 * CO23;
    delta_C3 = carbon_price * CO2_complete3 * 100;

    delta_C_matrix3 = reshape(delta_C3, [42,313])';
    VA_new3 = va_ratio .* X3;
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

%% 6. Express each effect as a share of the total reduction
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

%% 7. Export the national decomposition and regional results
writematrix(decomp_total, 'CO2_decomposition_by_carbon_price.csv');
writematrix(decomp_share, 'CO2_decomposition_share_by_carbon_price.csv');

for s = 1:num_scenarios
    cp = carbon_price_list(s);

    % Export one column per MRIO sector.
    writematrix(X_city_sector_full(:,:,s), ...
        sprintf('X_city_sector_full_%d.csv', cp));

    writematrix(CO2_city_sector_full(:,:,s), ...
        sprintf('CO2_city_sector_full_%d.csv', cp));

    writematrix(CVA_city_sector_full(:,:,s), ...
        sprintf('CVA_city_sector_full_%d.csv', cp));

    % Export one column per sector group.
    writematrix(X_city_sector_8_full(:,:,s), ...
        sprintf('X_city_sector_8_%d.csv', cp));

    writematrix(CO2_city_sector_8_full(:,:,s), ...
        sprintf('CO2_city_sector_8_%d.csv', cp));

    writematrix(CVA_city_sector_8_full(:,:,s), ...
        sprintf('CVA_city_sector_8_%d.csv', cp));

    writematrix(carbon_cost_8_full(:,:,s), ...
        sprintf('carbon_cost_city_sector_8_%d.csv', cp));

    writematrix(VA_8_full(:,:,s), ...
        sprintf('VA_city_sector_8_%d.csv', cp));
end

% GroupID identifies the corresponding column in the eight-group files.
T_group = table((1:num_groups)', group_names, ...
    'VariableNames', {'GroupID','GroupName'});
writetable(T_group, 'sector_8_group_names.csv');

disp('National decomposition complete.');
disp('Output files');
disp('- CO2_decomposition_by_carbon_price.csv');
disp('- CO2_decomposition_share_by_carbon_price.csv');
disp('- X_city_sector_full_*.csv');
disp('- CO2_city_sector_full_*.csv');
disp('- CVA_city_sector_full_*.csv');

%% 8. Combine prices, regions and sector groups in a single table
output_table_8 = table();

for s = 1:num_scenarios
    cp = carbon_price_list(s);

    CVA_8 = CVA_city_sector_8_full(:,:,s);
    X_8   = X_city_sector_8_full(:,:,s);
    CO2_8 = CO2_city_sector_8_full(:,:,s);
    CC_8  = carbon_cost_8_full(:,:,s);
    VA8   = VA_8_full(:,:,s);

    % CityID includes all 313 MRIO regions in their original order.
    [CityID, GroupID] = ndgrid(1:313, 1:num_groups);

    GroupName = group_names(GroupID(:));

    T = table( ...
        repmat(cp, numel(CVA_8), 1), ...
        CityID(:), ...
        GroupID(:), ...
        GroupName, ...
        X_8(:), ...
        CO2_8(:), ...
        CC_8(:), ...
        VA8(:), ...
        CVA_8(:), ...
        'VariableNames', { ...
        'CarbonPrice','CityID','GroupID','GroupName', ...
        'Output','CO2','CarbonCost','VA','CVA'} ...
    );

    output_table_8 = [output_table_8; T];
end

writetable(output_table_8, 'CVA_city_sector_8_long_all_scenarios.csv');

disp('Saved results for the eight sector groups in CVA_city_sector_8_long_all_scenarios.csv.');
