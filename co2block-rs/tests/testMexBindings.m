function snapshot_check = testMexBindings()
T = 10:10:150;

tic;
for i = 1:numel(T)
    input = struct(...
        'input_csv', 'tests/global-study.csv' ...
        , 'min_well_spacing_km', 2.0 ...
        , 'well_radius_cm', 20. ...
        , 'injection_duration_y', double(T(i))...
        , 'bisection_depth', uint8(2) ...
        );
    snapshot{i} = co2block_mex(input);
    assert(~isempty(input))
end
toc;

snapshot = cell2mat(snapshot);
snapshot_check = snapshot;

load("tests/snapshot.mat","snapshot");

for i=1:numel(snapshot)
    for s=1:numel(snapshot(i).explored_steps)
        steps = snapshot(i).explored_steps(s);
        steps_check = snapshot_check(i).explored_steps(s);
        if all(...
                isnan(steps.rates_mt_per_y) ...
                & isnan(steps_check.rates_mt_per_y)...
                )
            assert(isequal(steps.placement_step_km,steps_check.placement_step_km));
            continue;
        end
        assert(isequal(steps,steps_check));
    end
end
end