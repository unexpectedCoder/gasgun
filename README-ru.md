# GasGun crate

Данный крейт содержит функции решения (решатели) [*задачи Лагранжа*](https://press.bmstu.ru/catalog/item/6581/) о разгоне тела сжатым газом.

Основное предназначение крейта - ускорение расчётов при решении оптимизационных задач по сравнению с реализацией на Python.

Дополнительно крейт полезен для студентов, желающих изучить Rust для написания более производительных расчётных программ.

## Quickstart

```rust
use gasgun::{LagrangeSolver, State, Task};
// LagrangeSolver - решатель в лагранжевых координатах
//      (численная схема фон Неймана)
// State - хранит текущее состояние системы
// Task - хранит параметры задачи

fn main() {
    // Инициализация параметров задачи из файла данных
    let task =
        Task::from_csv(Path::new("./task.csv")).unwrap();

    // Описание функции остановки расчётов:
    // расчёт останавливается, когда выполнено любое из условий:
    //  - достигнута требуемая скорость;
    //  - достигнут конец трубы;
    //  - достигнуто максимальное число итераций расчётов
    let v_required = 100.;  // требуемая скорость тела
    let termination = Box::new(
        move |task: &Task, st: &State|
            *st.v.last().unwrap() > v_required
            || *st.x.last().unwrap() > task.tube_len
    );

    // Инициализация решателя
    let solver =
        LagrangeSolver::new_with_termination(termination, 10_000);

    // Решение задачи
    let solution = solver.solve(&task);

    // Сохранение результатов в CSV файл
    solution.to_csv(
        Path::new("./results-lag-time.csv"),
        Path::new("./results-lag-mesh.csv")
    ).unwrap();
}
```

Файл с данными о задаче выглядит следующим образом:

```csv
piston_mass,piston_coordinate,tube_diameter,tube_len,pressure,gas_const,k,temperature,ku,n_mesh_cells
0.1,0.5,0.03,2,5e6,287,1.4,300,0.7,300
```

Можно инициализировать задачу и напрямую:

```rust
let task = Task {
    piston_mass: 0.1,
    piston_coordinate: 0.5,
    tube_diameter: 0.03,
    // ...
}
```

Результат решения можно сохранить в CSV файлы.
При этом в один файл сохраняется решение в зависимости от времени (`results-lag-time.csv`), в другой - распределения параметров системы на последней итерации расчёта (`results-lag-mesh.csv`). Заголовки этих файлов следующие:

* `results-lag-time.csv`:
```csv
t,x_piston,v_piston,p_piston,p_breech
```
* `results-lag-mesh.csv`:
```csv
x,v,p,rho,e
```

Файлы с результатами удобно обрабатывать с помощью Python.
В [скрипте](plot_lagrange.py) показан пример загрузки и визуализации результатов:

<img src="example-pics/pressures.png" alt="pressures" width="400"/>

<img src="example-pics/speed_and_coordinate.png" alt="speed_and_coordinate" width="400"/>

<img src="example-pics/distributions.png" alt="distributions" width="600"/>

## Решатели

Реализовано 2 решателя:

1. `LagrangeSolver`: решение задачи в лагранжевых координатах с использованием [численной схемы фон Неймана](https://press.bmstu.ru/catalog/item/6581/).
2. `EulerSolver`: решение задачи в эйлеровых координатах (на расчётной сетке с подвижной границей) с использованием численной схемы [AUSM+](https://press.bmstu.ru/catalog/item/6581/).

### `LagrangeSolver`

Решается система дифференциальных уравнений в частных производных:

$$
\frac{d}{dt} \left(\frac 1 \rho \right)
- \frac{\partial v}{\partial q}
= 0;
$$

$$
\frac{dv}{dt} + \frac{\partial p}{\partial q} = 0;
$$

$$
\frac{d\varepsilon}{dt} + p \frac{\partial v}{\partial q} = 0;
$$

$$
m_п \frac{dv_п}{dt} = p_п S.
$$

Здесь $q$ - массовая (лагранжева) координата; $S$ - площадь круглого сечения трубы диаметра $d$:

$$
q = \int\limits_{x_1}^{x_2} \rho S \,dx;
$$

$$
S = \frac{\pi d^2}{4}.
$$

Численная схема фон Неймана:

$$
v_i^{n+1} = v_i^n - \tau^n S \frac{
    p_{i+1/2}^n - p_{i-1/2}^n
}{
    (q_{i+1/2} + q_{i-1/2})/2 + q_i
},
$$

$$
x_i^{n+1} = x_i^n + v_i^{n+1} \tau^n,
$$

$$
\rho_{i+1/2}^{n+1} = \frac{
    q_{i+1/2}
}{
    S (x_{i+1}^{n+1} - x_i^{n+1})
},
$$

$$
\varepsilon_{i+1/2}^{n+1} = \varepsilon_{i+1/2}^n - \frac{
    \tau^n
}{
    q_{i+1/2}
}
\frac{S (p_{i+1/2}^{n+1} + p_{i+1/2}^n)}{2}
(v_{i+1}^{n+1} - v_i^{n+1}),
$$

$$
p_{i+1/2}^{n+1} = (k - 1) \rho_{i+1/2}^{n+1} \varepsilon_{i+1/2}^{n+1}.
$$

Для подавления возможных осцилляций на физических разрывах используется фильтр Шумана по скорости с параметром $h$ и сглаживание по временному шагу с коэффициентом $w$:

$$
\hat v_i^n = \frac{1}{h+2} (
    v_{i-1}^n + h v_i^n + v_{i+1}^n
);
$$

$$
\hat\tau^{n+1} = \begin{cases}
    w \tau^n, & \text{если } \tau^{n+1} > w \tau^n, \\
    \tau^{n+1}, & \text{иначе}.
\end{cases}
$$
