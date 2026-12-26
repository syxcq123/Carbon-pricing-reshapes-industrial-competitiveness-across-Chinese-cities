% RUN_CITY_DECOMPOSITION  Decompose regional CO2 reductions by mechanism.
%   Compare each nonzero price with the 2017 zero-price baseline. Report
%   technology, demand and trade effects in Mt CO2 and their shares in percent.
%   CityID follows the MRIO order for 309 cities and four province-level regions.
%
%   This script reads the four model inputs directly. It writes one CSV file
%   per nonzero price and one combined table for all four prices.
%   See also SIMULATE_CARBON_PRICE, RUN_MAIN_SIMULATION.

clear; clc;

%% 1. Read the same inputs and price order as the Full simulation
m = load_full_inputs();
num_scenarios = numel(m.prices);
n_city = 313;
n_sector = 42;

all_city_decomp = cell(num_scenarios-1, 1);

%% 2. Compare each nonzero carbon price with the baseline
for s = 2:num_scenarios
    carbon_price = m.prices(s);
    fprintf('Decomposing regional CO2 reductions at %d RMB/t CO2.\n', carbon_price);

    % Apply the same sector multipliers to all regions before trade reallocation.
    intensity_adjusted = m.intensity_base .* repmat(m.intensity_ratio(:,s), n_city, 1);
    F_adjusted = m.F .* repmat(m.Final_change(:,s), n_city, size(m.F,2));

    % E0 uses baseline intensity, final demand and sourcing at zero carbon price.
    [~, CO2_E0] = simulate_carbon_price( ...
        0, m.intensity_base, m.F, m.Z, m.L, m.EX, 0);

    % E1 changes emissions intensity while holding demand and sourcing fixed.
    [~, CO2_E1] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, m.F, m.Z, m.L, m.EX, 0);

    % E2 also adjusts final demand, retaining the original sourcing shares.
    [~, CO2_E2] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, m.Z, m.L, m.EX, 0);

    % E3 also reallocates final and intermediate purchases across suppliers.
    [~, CO2_E3] = simulate_carbon_price( ...
        carbon_price, intensity_adjusted, F_adjusted, m.Z, m.L, m.EX, 1);

    % Sum the 42 sectors within each region for each model state.
    CO2_E0_city = sum(reshape(CO2_E0, [n_sector, n_city])', 2);
    CO2_E1_city = sum(reshape(CO2_E1, [n_sector, n_city])', 2);
    CO2_E2_city = sum(reshape(CO2_E2, [n_sector, n_city])', 2);
    CO2_E3_city = sum(reshape(CO2_E3, [n_sector, n_city])', 2);

    % Positive differences represent avoided emissions in Mt CO2.
    Tech_city   = CO2_E0_city - CO2_E1_city;
    Demand_city = CO2_E1_city - CO2_E2_city;
    Trade_city  = CO2_E2_city - CO2_E3_city;
    Total_city  = CO2_E0_city - CO2_E3_city;

    % Express each contribution as a percentage of the regional reduction.
    % Set nonfinite shares to zero when the total reduction is zero.
    Tech_share   = Tech_city ./ Total_city * 100;
    Demand_share = Demand_city ./ Total_city * 100;
    Trade_share  = Trade_city ./ Total_city * 100;

    Tech_share(isnan(Tech_share) | isinf(Tech_share)) = 0;
    Demand_share(isnan(Demand_share) | isinf(Demand_share)) = 0;
    Trade_share(isnan(Trade_share) | isinf(Trade_share)) = 0;

    % Select the largest signed share. Ties follow the order in shares.
    dominant_type = strings(n_city,1);

    for i = 1:n_city
        shares = [Tech_share(i), Demand_share(i), Trade_share(i)];
        [~, max_id] = max(shares);

        if max_id == 1
            dominant_type(i) = "Technology-dominated";
        elseif max_id == 2
            dominant_type(i) = "Demand-dominated";
        else
            dominant_type(i) = "Trade-dominated";
        end
    end

    % Retain the original MRIO region order in each scenario table.
    T = table( ...
        repmat(carbon_price, n_city, 1), ...
        (1:n_city)', ...
        CO2_E0_city, ...
        CO2_E3_city, ...
        Tech_city, ...
        Demand_city, ...
        Trade_city, ...
        Total_city, ...
        Tech_share, ...
        Demand_share, ...
        Trade_share, ...
        dominant_type, ...
        'VariableNames', { ...
        'CarbonPrice','CityID','BaselineCO2','ScenarioCO2', ...
        'TechnologyEffect','DemandEffect','TradeEffect','TotalReduction', ...
        'TechnologyShare','DemandShare','TradeShare','DominantMechanism'} ...
    );

    all_city_decomp{s-1} = T;

    writetable(T, fullfile(m.out, sprintf('city_decomposition_CP_%d.csv', carbon_price)));
end

%% 3. Export the combined regional decomposition
writetable(vertcat(all_city_decomp{:}), fullfile(m.out, 'city_decomposition_all_scenarios.csv'));

disp('Regional decomposition complete.');
disp('Output files');
disp('- city_decomposition_CP_150.csv');
disp('- city_decomposition_CP_200.csv');
disp('- city_decomposition_CP_300.csv');
disp('- city_decomposition_CP_500.csv');
disp('- city_decomposition_all_scenarios.csv');
