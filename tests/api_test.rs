use std::path::Path;

use gasgun::LagrangeTask;


#[test]
fn test_lagrange_solver() {
    LagrangeTask::from_csv(
        Path::new("./task_data.csv")
    ).unwrap().solve().to_csv(Path::new("./lagrange_results.csv")).unwrap();
    assert!(true);
}
