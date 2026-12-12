# Справочник API

Страница генерируется автоматически из docstring'ов модулей. В `members`
перечислены только публичные функции.

## Модель

::: dyngul.DyngulModel
    options:
      members:
        - run
        - get_final_profile
        - get_results_as_dataframe
        - plot_profiles
        - plot_incision_panels
        - plot_mesh
      show_root_heading: true

## Сводка

::: dyngul.overview
    options:
      show_root_heading: true

## Врезание в ЦМР — `dyngul.incise`

::: dyngul.incise
    options:
      members:
        - sample_line
        - check_line
        - incise_gully
        - warp_dem_to_bed
      show_root_heading: true
      show_root_full_path: false

## Визуализация — `dyngul.plot`

::: dyngul.plot
    options:
      members:
        - plot_profiles
        - plot_incision_panels
        - gully_mesh
        - map_incision
        - map_incision_3d
      show_root_heading: true
      show_root_full_path: false

## Ввод/вывод — `dyngul.io`

::: dyngul.io
    options:
      members:
        - load_project
        - read_config_toml
        - read_morph_csv
        - read_discharges_csv
        - read_line_csv
        - read_gpkg_line
        - write_project
        - write_config_toml
        - write_morph_csv
        - write_discharges_csv
        - v1_to_project
        - v2_to_project
        - read_param
        - read_ln0_new
        - read_discharges_new
        - read_ln0
        - read_param2
        - read_discharges
        - attach_dates
        - distribute_year_dates
      show_root_heading: true
      show_root_full_path: false
