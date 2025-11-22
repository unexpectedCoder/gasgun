use std::path::Path;

use gasgun::{LagrangeSolver, Task};


#[test]
fn test_lagrange_solver_len_termination() {
    let task = Task::from_csv(Path::new("./task.csv")).unwrap();
    let solver = LagrangeSolver::new_with_len_termination();
    solver.solve(&task).to_csv(
        Path::new("./results-lag-time.csv"),
        Path::new("./results-lag-mesh.csv")
    ).unwrap();
    assert!(true);
}

// #[test]
// fn test_lagrange_solver_time_termination() {
//     let task = Task::from_csv(Path::new("./task.csv")).unwrap();
//     let solver =
//         LagrangeSolver::new_with_time_termination(0.0007);
//     solver.solve(&task).to_csv(
//         Path::new("./results-lag-time.csv"),
//         Path::new("./results-lag-mesh.csv")
//     ).unwrap();
//     assert!(true);
// }
