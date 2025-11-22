use std::path::Path;

use gasgun::{LagrangeSolver, Task};


#[test]
fn test_lagrange_solver() {
    let task = Task::from_csv(Path::new("./task.csv")).unwrap();
    let solver = LagrangeSolver::default();
    solver.solve(&task).to_csv(Path::new("./lagrange_results.csv")).unwrap();
    assert!(true);
}
