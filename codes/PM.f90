!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!!!
!!!    PRACTICA METAHEURISTICAS: EL PROBLEMA DE CUBRIMIENTO
!!!
!!!       DANIEL RODRIGUEZ CALDERON Y JAVIER CABRERA TORRES
!!!
!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!!!
!!!    NOTA: Se elige una redaccion basada en la notacion de los pdfs del curso de TAO
!!!          con ligeras alteraciones de la misma para claridad en la lectura del algoritmo
!!!
!!!          Ademas, se opta por una redaccion del codigo en ingles, con comentarios en español
!!!
!!!          Algunas partes de las subrutinas programadas se han extraído de la práctica P1 del 
!!!          curso
!!!
!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@


!!! MODULO DE METODOS EMPLEADOS

MODULE SET_COVERING
  USE ISO_FORTRAN_ENV, ONLY: REAL64, INT64

  USE NR, ONLY: gamdev ! Generador de numero aleatorios mediante distribucion Gamma (nr_gamma.f90 + modulos.f90)
  
  USE, INTRINSIC :: IEEE_ARITHMETIc, ONLY: IEEE_IS_FINITE
  

  IMPLICIT NONE
  
  INTEGER, PARAMETER :: double_precision = REAL64
  INTEGER :: nrows, ncols, nnz

  INTEGER, ALLOCATABLE :: cost_order(:), row_degree(:)
  INTEGER, ALLOCATABLE :: row_ptr(:), row_col_idx(:)
  INTEGER, ALLOCATABLE :: col_ptr(:), col_row_idx(:)

  REAL(double_precision), ALLOCATABLE :: C(:)

  INTEGER, PARAMETER :: max_evaluations = 1000000, local_candidates = HUGE(1), local_sweeps = 100
  INTEGER, PARAMETER :: tabu_tenure = 7, tabu_candidates = 18
  INTEGER, PARAMETER :: k_max = 6

  REAL(double_precision), PARAMETER :: scarcity_beta = 0.5_double_precision
  REAL(double_precision), PARAMETER :: rcl_alpha = 0.15_double_precision
  REAL(double_precision), PARAMETER :: frequency_weight = 0.02_double_precision

  INTEGER :: evaluations, trace_unit
  INTEGER(INT64) :: random_state

  REAL(double_precision) :: best_cost, start_time
  REAL(double_precision) :: max_cpu_seconds = 60.0_double_precision

  LOGICAL, ALLOCATABLE :: best_solution(:)


CONTAINS

  !!! READ_DATA — LECTURA DISPERSA DE INSTANCIA
  !!
  !! - Lee las dimensiones, los costes y las incidencias del archivo PATH
  !!
  !! - En la primera pasada, obtiene los grados de fila y cuenta las incidencias
  !!
  !! - En la segunda pasada, construye el almacenamiento por filas (CSR)
  !!
  !! - Construye la vista por columnas (CSC) y ordena las columnas por coste decreciente

  SUBROUTINE READ_DATA(PATH)
    CHARACTER(*), INTENT(IN) :: PATH

    INTEGER :: data_unit, i, j, k, pos, prev_pos, start_pos, nind, M_read, N_read

    INTEGER(INT64) :: nnz_total

    INTEGER, ALLOCATABLE :: idx_temp(:), ncolj(:), row_mark(:)


    OPEN(NEWUNIT = data_unit, FILE = TRIM(PATH), STATUS = 'old', ACTION = 'read')

    READ(data_unit, *) nrows, ncols

    ALLOCATE(C(ncols), cost_order(ncols), row_degree(nrows), row_ptr(nrows + 1), col_ptr(ncols + 1))
    ALLOCATE(idx_temp(ncols), ncolj(ncols), row_mark(ncols))

    ncolj    = 0
    row_mark = 0

    READ(data_unit, *) C

    nnz_total = 0_INT64

    DO i = 1, nrows
      READ(data_unit, *) k

      row_ptr(i)    = k
      row_degree(i) = k
      nnz_total     = nnz_total + INT(k, INT64)

      READ(data_unit, *) idx_temp(1:k)

      DO pos = 1, k
        j           = idx_temp(pos)
        row_mark(j) = i

      ENDDO

    ENDDO

    nnz = INT(nnz_total)

    ALLOCATE(row_col_idx(nnz), col_row_idx(nnz))

    REWIND(data_unit)

    READ(data_unit, *) M_read, N_read
    READ(data_unit, *) C

    start_pos = 1

    DO i = 1, nrows
      nind       = row_ptr(i)
      row_ptr(i) = start_pos

      READ(data_unit, *) k
      READ(data_unit, *) row_col_idx(start_pos:start_pos + nind - 1)

      DO pos = start_pos, start_pos + nind - 1
        j             =  row_col_idx(pos)
        row_mark(j)   =  i
        ncolj(j)      =  ncolj(j) + 1

      ENDDO

      start_pos = start_pos + nind

    ENDDO

    row_ptr(nrows + 1) = start_pos

    CLOSE(data_unit)

    start_pos = 1

    DO j = 1, ncols
      col_ptr(j) =  start_pos
      start_pos  =  start_pos + ncolj(j)

    ENDDO

    col_ptr(ncols + 1) = start_pos
    ncolj              = 0

    DO i = 1, nrows
      DO pos = row_ptr(i), row_ptr(i + 1) - 1
        j                                  = row_col_idx(pos)
        col_row_idx(col_ptr(j) + ncolj(j)) = i
        ncolj(j)                           = ncolj(j) + 1

      ENDDO

    ENDDO

    DEALLOCATE(idx_temp, ncolj, row_mark)

    cost_order = [(j, j = 1, ncols)]

    DO i = 2, ncols
      k        = cost_order(i)
      prev_pos = i - 1

      DO WHILE (prev_pos >= 1)
        IF (C(cost_order(prev_pos)) >= C(k)) EXIT

        cost_order(prev_pos + 1) = cost_order(prev_pos)
        prev_pos                 = prev_pos - 1

      ENDDO

      cost_order(prev_pos + 1) = k

    ENDDO

  ENDSUBROUTINE


  !!! COST — VALOR OBJETIVO DEL CUBRIMIENTO
  !!
  !! - Recibe el vector logico X
  !!
  !! - Devuelve z(X), la suma de los costes C(j) de las columnas seleccionadas

  REAL(double_precision) FUNCTION COST(X)
    LOGICAL, INTENT(IN) :: X(:)


    COST = SUM(C, MASK = X)

  END FUNCTION


  !!! COMPUTE_COVERAGE — RECUENTO DE COBERTURA POR FILA
  !!
  !! - Recorre las incidencias de las columnas seleccionadas en X
  !!
  !! - Devuelve en ncol(i) cuantas de esas columnas cubren la fila i
  !!
  !! - Un valor de 0 indica una fila descubierta; un valor de 1, cobertura unica

  SUBROUTINE COMPUTE_COVERAGE(X, ncol)
    LOGICAL, INTENT(IN) :: X(:)

    INTEGER, INTENT(OUT) :: ncol(:)

    INTEGER :: i, j, pos


    ncol = 0

    DO j = 1, ncols
      IF (.NOT. X(j)) CYCLE

      DO pos = col_ptr(j), col_ptr(j + 1) - 1
        i       = col_row_idx(pos)
        ncol(i) = ncol(i) + 1

      ENDDO

    ENDDO

  ENDSUBROUTINE


  !!! REMOVE_REDUNDANT — ELIMINACION DE COLUMNAS REDUNDANTES
  !!
  !! - Parte de un cubrimiento factible X y calcula sus coberturas
  !!
  !! - Examina las columnas seleccionadas en orden de coste decreciente
  !!
  !! - Retira una columna solo si todas sus filas conservan otra cobertura
  !!
  !! - Actualiza ncol tras cada retirada y devuelve X modificada
    
  SUBROUTINE REMOVE_REDUNDANT(X)
    LOGICAL, INTENT(INOUT) :: X(:)

    INTEGER :: ncol(nrows), k, j, pos, i

    LOGICAL :: remove


    CALL COMPUTE_COVERAGE(X, ncol)

    DO k = 1, ncols
      j = cost_order(k)

      IF (.NOT. X(j)) CYCLE

      remove = .TRUE.

      DO pos = col_ptr(j), col_ptr(j + 1) - 1
        i = col_row_idx(pos)

        IF (ncol(i) <= 1) THEN
          remove = .FALSE.
          EXIT

        ENDIF

      ENDDO

      IF (remove) THEN
        X(j) = .FALSE.

        DO pos = col_ptr(j), col_ptr(j + 1) - 1
          i       = col_row_idx(pos)
          ncol(i) = ncol(i) - 1

        ENDDO

      ENDIF

    ENDDO

  ENDSUBROUTINE


  !!! GREEDY_CONSTRUCT — CONSTRUCCION Y REPARACION VORAZ
  !!
  !! - Completa una seleccion X vacia o parcial hasta cubrir todas las filas
  !!
  !! - Actualiza la cobertura y la ganancia de las columnas disponibles
  !!
  !! - Modos 1 y 2: Maximizan globalmente cobertura nueva y cobertura nueva
  !!                por coste, respectivamente
  !!
  !! - Modos 3 y 4: Eligen la fila descubierta con menos alternativas y
  !!                minimizan el coste o el coste por cobertura nueva
  !!
  !! - Modos 5 y 6: Toman la primera fila descubierta y priorizan el menor
  !!                coste o la mayor cobertura nueva por coste
  !!
  !! - Modo 7: Pondera la cobertura nueva por el inverso del grado de cada fila
  !!
  !! - Modo 8: Emplea los costes reducidos para guiar la reparacion lagrangiana

  SUBROUTINE GREEDY_CONSTRUCT(mode, X, reduced_cost)
    INTEGER, INTENT(IN) :: mode

    LOGICAL, INTENT(INOUT) :: X(:)

    REAL(double_precision), INTENT(IN), OPTIONAL :: reduced_cost(:)

    INTEGER :: ncol(nrows), gain(ncols), u(nrows), i, j, k, p, start_pos, pos

    REAL(double_precision) :: v, vmax, vmin, row_weights(nrows)

    LOGICAL :: eligible(ncols)
    LOGICAL :: m(nrows), n(ncols)


    CALL COMPUTE_COVERAGE(X, ncol)

    m           = ncol == 0
    n           = .NOT. X
    gain        = 0
    row_weights = 0

    DO i = 1, nrows
      IF (.NOT. m(i)) CYCLE

      row_weights(i) = 1.0_double_precision / REAL(row_degree(i), double_precision)

      DO pos = row_ptr(i), row_ptr(i + 1) - 1
        j       = row_col_idx(pos)
        gain(j) = gain(j) + 1

      ENDDO

    ENDDO

    DO WHILE (ANY(m))

      IF (mode >= 1 .AND. mode <= 4) THEN
        gain = 0

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          DO pos = row_ptr(i), row_ptr(i + 1) - 1
            j = row_col_idx(pos)

            IF (n(j)) gain(j) = gain(j) + 1

          ENDDO

        ENDDO

      ENDIF

      IF (mode == 3 .OR. mode == 4) THEN
        u = 0

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          DO pos = row_ptr(i), row_ptr(i + 1) - 1
            j = row_col_idx(pos)

            IF (n(j)) u(i) = u(i) + 1

          ENDDO

        ENDDO

      ENDIF

      p = 0

      IF (mode == 3 .OR. mode == 4 .OR. mode == 6 .OR. mode == 5) THEN

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          IF (p == 0) THEN
            p = i

          ELSE IF (mode == 3 .OR. mode == 4) THEN
            IF (u(i) < u(p)) p = i

          ENDIF

          IF (mode == 6 .OR. mode == 5) EXIT

        ENDDO

      ENDIF

      eligible = .TRUE.

      IF (p > 0) THEN
        eligible = .FALSE.
        eligible(row_col_idx(row_ptr(p):row_ptr(p + 1) - 1)) = .TRUE.

      ENDIF

      k    = 0
      vmax = - HUGE(1.0_double_precision)
      vmin = HUGE(1.0_double_precision)

      DO j = 1, ncols
        IF (.NOT. n(j) .OR. gain(j) == 0) CYCLE
        IF (.NOT. eligible(j)) CYCLE

        SELECT CASE (mode)

        ! Modo 1: Metodos 1 (G1var), 2 (G1v+R) y 13 (G1v+R+LS)
        !         Maximizar cobertura nueva

        CASE (1)
          v = REAL(gain(j), double_precision)

        ! Modo 2: Metodos 3 (G2var), 4 (G2v+R), 14 (G2v+R+LS) y 18 (HLagr)
        !         Maximizar cobertura nueva/coste

        CASE (2)
          v = REAL(gain(j), double_precision) / C(j)

        ! Modo 3: Metodos 5 (G1row) y 6 (G1r+R)
        !         Fila con menos alternativas; minimizar coste

        CASE (3)
          v = C(j)

        ! Modo 4: Metodos 7 (G2row) y 8 (G2r+R)
        !         Fila con menos alternativas; minimizar coste/cobertura nueva

        CASE (4)
          v = C(j) / REAL(gain(j), double_precision)

        ! Modo 5: Metodos 9 (G1r-I) y 10 (G1r-I+R).
        !         Primera fila descubierta por indice; minimizar coste

        CASE (5)
          v = C(j)

        ! Modo 6: Metodos 11 (G2r-I) y 12 (G2r-I+R)
        !         Primera fila descubierta por indice; maximizar cobertura nueva/coste

        CASE (6)
          v = REAL(gain(j), double_precision) / C(j)

        ! Modo 7: Metodos 15 (Scarcity) y 16 (Scarcity+R)
        !         Maximizar cobertura ponderada/coste

        CASE (7)
          v = SUM(row_weights(col_row_idx(col_ptr(j):col_ptr(j + 1) - 1))) / C(j)

        ! Modo 8: Metodo 18 (HLagr)
        !         Maximizar cobertura nueva dividida por el coste reducido ajustado

        CASE (8)
          v = REAL(gain(j), double_precision) / (MAX(0.0_double_precision, reduced_cost(j)) + 0.1_double_precision * C(j))

        CASE DEFAULT
          ERROR STOP

        END SELECT

        IF (mode == 3 .OR. mode == 4 .OR. mode == 5) THEN

          IF (v < vmin) THEN
            vmin = v
            k    = j

          ENDIF

        ELSE

          IF (v > vmax) THEN
            vmax = v
            k    = j

          ENDIF

        ENDIF

      ENDDO

      IF (k == 0) ERROR STOP

      X(k) = .TRUE.

      DO start_pos = col_ptr(k), col_ptr(k + 1) - 1
        i = col_row_idx(start_pos)

        IF (ncol(i) == 0) THEN
          row_weights(i) = 0

          IF (mode < 1 .OR. mode > 4) THEN
            DO pos = row_ptr(i), row_ptr(i + 1) - 1
              j       = row_col_idx(pos)
              gain(j) = gain(j) - 1

            ENDDO

          ENDIF

        ENDIF

        ncol(i) = ncol(i) + 1

      ENDDO

      m = ncol == 0
      n = .NOT. X

    ENDDO

  ENDSUBROUTINE


  !!! LAGRANGIAN_HEURISTIC — HEURISTICA LAGRANGIANA
  !!
  !! - Construye y poda una solucion inicial con el modo 2 de GREEDY_CONSTRUCT
  !!
  !! - Calcula costes reducidos y conserva la mejor cota inferior con un margen numerico
  !!
  !! - Repara con el modo 8, poda y conserva el mejor cubrimiento factible
  !!
  !! - Actualiza los multiplicadores no negativos mediante subgradientes y ajusta el paso si la cota se
  !!   estanca
  !!
  !! - Devuelve el cubrimiento, la cota inferior y el numero de iteraciones
  
  SUBROUTINE LAGRANGIAN_HEURISTIC(X, cinf, niter)
    LOGICAL, INTENT(OUT) :: X(:)

    REAL(double_precision), INTENT(OUT) :: cinf
 
    INTEGER, INTENT(OUT) :: niter

    INTEGER, PARAMETER :: max_iterES = 300, stall_limit = 25

    REAL(double_precision), PARAMETER :: tol = 1.0E-9_double_precision, lambda_min = 0.01_double_precision
    REAL(double_precision) :: pi(nrows), reduced_cost(ncols), subgrad(nrows)
    REAL(double_precision) :: dual_value, upper_bound, z_trial, norm2, step, LAMBDA, prev_low_bound, round_margin

    INTEGER :: ncol(nrows), iter, i, j, pos, stall

    LOGICAL :: x_lagr(ncols), Y(ncols)


    X = .FALSE.

    CALL GREEDY_CONSTRUCT(2, X)
    CALL REMOVE_REDUNDANT(X)

    upper_bound = COST(X)

    pi     = 0.0_double_precision
    cinf   = 0.0_double_precision
    LAMBDA = 2.0_double_precision
    stall  = 0
    niter  = 0

    DO iter = 1, max_iterES
      niter        = iter
      reduced_cost = C

      DO i = 1, nrows
        DO pos = row_ptr(i), row_ptr(i + 1) - 1
          j               = row_col_idx(pos)
          reduced_cost(j) = reduced_cost(j) - pi(i)

        ENDDO

      ENDDO

      x_lagr          = reduced_cost < 0.0_double_precision
      dual_value      = SUM(pi) + SUM(reduced_cost, MASK = x_lagr)
      round_margin    = 1.0E-10_double_precision *(1.0_double_precision + SUM(ABS(pi)) + SUM(ABS(reduced_cost)))
      prev_low_bound  = cinf
      cinf            = MAX(cinf, dual_value - round_margin)

      IF (cinf > prev_low_bound + tol) THEN
        stall = 0

      ELSE
        stall = stall + 1

      ENDIF

      CALL COMPUTE_COVERAGE(x_lagr, ncol)

      subgrad = 1.0_double_precision - REAL(ncol, double_precision)
      norm2   = DOT_PRODUCT(subgrad, subgrad)
      Y       = x_lagr

      CALL GREEDY_CONSTRUCT(8, Y, reduced_cost)
      CALL REMOVE_REDUNDANT(Y)

      z_trial = COST(Y)

      IF (z_trial < upper_bound - tol) THEN
        X           = Y
        upper_bound = z_trial

      ENDIF

      IF (norm2 <= tol) EXIT

      IF (upper_bound - cinf <= tol * MAX(1.0_double_precision, ABS(upper_bound))) EXIT

      IF (stall >= stall_limit) THEN
        LAMBDA = MAX(lambda_min, 0.5_double_precision * LAMBDA)
        stall  = 0

      ENDIF

      step = LAMBDA * MAX(0.0_double_precision, upper_bound - dual_value) / norm2

      IF (step <= tol) EXIT
      pi = MAX(0.0_double_precision, pi + step * subgrad)

    ENDDO

  ENDSUBROUTINE


  !!! WRITE_SOL — ESCRITURA DE LA SOLUCION
  !!
  !! - Comprueba que todas las filas esten cubiertas antes de escribir
  !!
  !! - Muestra el metodo, el valor objetivo, el tiempo de CPU y el numero de columnas seleccionadas
  !!
  !! - Lista los indices con X(j) = .TRUE. en grupos de 12
  
  SUBROUTINE WRITE_SOL(sol_unit, method, X, cpu_time)
    INTEGER, INTENT(IN) :: sol_unit

    CHARACTER(*), INTENT(IN) :: method

    LOGICAL, INTENT(IN) :: X(:)

    REAL(double_precision), INTENT(IN) :: cpu_time

    INTEGER :: ncol(nrows), j, k


    CALL COMPUTE_COVERAGE(X, ncol)

    ! Comprobacion de factibilidad

    IF (ANY(ncol < 1)) THEN
      WRITE(*, '(A,A)') ' ERROR: Solucion NO factible ', TRIM(method)

    ENDIF

    ! Escritura si la solucion es factible

    WRITE(sol_unit, '(/, A)') REPEAT('-', 204)
    WRITE(sol_unit, '(A)') ' ALGORITMO:   ' // TRIM(method)
    WRITE(sol_unit, '(A)') REPEAT('-', 204)
    WRITE(sol_unit, '(/, A, F18.8)') ' Val_obj (z(x))    = ', COST(X)
    WRITE(sol_unit, '(A, F18.8)') ' Tiempo_CPU        = ', cpu_time
    WRITE(sol_unit, '(A, I18)') ' Num_var           = ', COUNT(X)
    WRITE(sol_unit, '(A)') ' Factibilidad      =               TRUE'
    WRITE(sol_unit, '(/, A, /)') ' Indx_1 (x):'

    k = 0

    DO j = 1, ncols
      IF (.NOT. X(j)) CYCLE

      WRITE(sol_unit, '(I7)', ADVANCE = 'NO') j

      k = k + 1

      IF (MOD(k, 12) == 0) WRITE(sol_unit, *)

    ENDDO

    IF (MOD(k, 12) /= 0) WRITE(sol_unit, *)

  ENDSUBROUTINE


  !!! WRITE_TABLES — ESCRITURA DE TABLAS COMPARATIVAS
  !!
  !! - Resume el valor objetivo, la brecha porcentual, el tiempo de CPU y el numero de columnas por
  !!   metodo
  !!
  !! - Para la brecha, usa z_ref si es positivo; si no, usa cinf cuando es positivo
  !!
  !! - Presenta Cinf donde corresponde, da formato a las cifras y escribe el tiempo total

  SUBROUTINE WRITE_TABLES(sol_unit, data_file, methods, method_costs, method_counts, method_times, cinf, z_ref)
    INTEGER, INTENT(IN) :: sol_unit

    CHARACTER(*), INTENT(IN) :: data_file, methods(:)

    REAL(double_precision), INTENT(IN) :: method_costs(:), method_times(:), cinf, z_ref

    INTEGER, INTENT(IN) :: method_counts(:)

    INTEGER, PARAMETER :: methods_per_block = 18, col_width = 20, file_width = 24

    INTEGER :: table_type, first, last, j, name_start, num_methods, line_width

    REAL(double_precision) :: reference, value

    LOGICAL :: has_lagr_reference, has_reference, show_bound

    CHARACTER(512) :: file_label
    CHARACTER(20) :: cell
    CHARACTER(180) :: title


    num_methods = SIZE(methods)
    name_start  = 0

    DO j = LEN_TRIM(data_file), 1, - 1
      IF (data_file(j:j) == '/' .OR. data_file(j:j) == ACHAR(92)) THEN
        name_start = j

        EXIT

      ENDIF

    ENDDO

    file_label = data_file(name_start + 1:LEN_TRIM(data_file))

    IF (LEN_TRIM(file_label) > file_width) file_label = '...' // TRIM(file_label(LEN_TRIM(file_label) - file_width + 4:))

    has_lagr_reference   = z_ref > 0.0_double_precision
    reference = cinf

    IF (has_lagr_reference) reference = z_ref

    has_reference = reference > 0.0_double_precision

    WRITE(sol_unit, '(//,A)') REPEAT('=', 204)
    WRITE(sol_unit, '(A)') ' RESUMEN TABULADO DE TODOS LOS METODOS'
    WRITE(sol_unit, '(A)') REPEAT('=', 204)

    DO table_type = 1, 4
      SELECT CASE (table_type)

      CASE (1)
        title = ' VALOR OBJETIVO (-)'

      CASE (2)
        IF (has_lagr_reference) THEN
          title = ' GAP RESPECTO A HLagr (%)'

        ELSE
          title = ' BRECHA RESPECTO A CINF (%)'

        ENDIF

      CASE (3)
        title = ' TIEMPOS DE CALCULO - CPU (s)'

      CASE (4)
        title = ' NUMERO DE COLUMNAS SELECCIONADAS (-)'

      END SELECT

      WRITE(sol_unit, '(/,A)') TRIM(title)

      DO first      = 1, num_methods, methods_per_block
        last        = MIN(first + methods_per_block - 1, num_methods)
        show_bound  = (last == num_methods) .AND. (table_type == 1 .OR. table_type == 2)
        line_width  = file_width + col_width *(last - first + 1)

        IF (show_bound) line_width = line_width + col_width

        WRITE(sol_unit, '(A)') REPEAT('-', line_width)
        WRITE(sol_unit, '(A24)', ADVANCE = 'NO') 'Archivo'

        DO j = first, last
          WRITE(sol_unit, '(A20)', ADVANCE = 'NO') TRIM(methods(j))

        ENDDO

        IF (show_bound) WRITE(sol_unit, '(A20)', ADVANCE = 'NO') 'Cinf'

        WRITE(sol_unit, *)
        WRITE(sol_unit, '(A)') REPEAT('-', line_width)
        WRITE(sol_unit, '(A24)', ADVANCE = 'NO') TRIM(file_label)

        DO j = first, last
          SELECT CASE (table_type)

          CASE (1)
            cell = FORMAT_NUMBER(method_costs(j))

          CASE (2)
            cell = 'N/D'

            IF (has_reference) THEN
              value = 100.0_double_precision *(method_costs(j) - reference) / reference
              cell  = FORMAT_NUMBER(value)

            ENDIF

          CASE (3)
            cell = FORMAT_NUMBER(method_times(j))

          CASE (4)
            WRITE(cell, '(i20)') method_counts(j)

          END SELECT

          WRITE(sol_unit, '(A20)', ADVANCE = 'NO') TRIM(ADJUSTL(cell))

        ENDDO

        IF (show_bound) THEN
          cell = 'N/D'

          IF (table_type == 1) cell = FORMAT_NUMBER(cinf)

          IF (table_type == 2 .AND. has_lagr_reference) THEN
            value = 100.0_double_precision * (z_ref - cinf) / z_ref
            cell  = FORMAT_NUMBER(value)

          ENDIF

          WRITE(sol_unit, '(A20)', ADVANCE = 'NO') TRIM(ADJUSTL(cell))

        ENDIF

        WRITE(sol_unit, *)
        WRITE(sol_unit, '(A)') REPEAT('-', line_width)

      ENDDO

    ENDDO

    WRITE(sol_unit, '(/,A,ES22.12)') ' Tiempo Total (s) = ', SUM(method_times)
    WRITE(sol_unit, '(A)') REPEAT('=', 204)

  ENDSUBROUTINE


  !!! FORMAT_NUMBER — FORMATO NUMERICO PARA TABLAS
  !!
  !! - Devuelve una cadena con seis decimales, o notacion cientifica si el valor no cabe
  !!
  !! - Devuelve N/D si el valor no es finito

  FUNCTION FORMAT_NUMBER(value) RESULT(cell)
    REAL(double_precision), INTENT(IN) :: value

    CHARACTER(20) :: cell


    IF (.NOT. IEEE_IS_FINITE(value)) THEN
      cell = 'N/D'

      RETURN

    ENDIF

    WRITE(cell, '(f20.6)') value

    IF (INDEX(cell, '*') > 0) WRITE(cell, '(es20.10)') value

  END FUNCTION


  !!! UNIFORM — GENERACION UNIFORME REPRODUCIBLE
  !!
  !! - Actualiza el estado Park-Miller mediante aritmetica INT64
  !!
  !! - Devuelve un valor en (0,1) sin utilizar RANDOM_NUMBER

  REAL(double_precision) FUNCTION UNIFORM()
    random_state = MOD(16807_INT64 * random_state, 2147483647_INT64)
    UNIFORM      = REAL(random_state, double_precision) / 2147483647.0_double_precision

  END FUNCTION


  !!! RANDOM_INDEX — SELECCION UNIFORME DE INDICE
  !!
  !! - Usa UNIFORM para elegir un entero entre 1 y num, ambos incluidos
  !!
  !! - Requiere un conjunto no vacio de indices

  INTEGER FUNCTION RANDOM_INDEX(num)
    INTEGER, INTENT(IN) :: num


    RANDOM_INDEX = 1 + INT(UNIFORM() * REAL(num, double_precision))

  END FUNCTION


  !!! CPU_LIMIT_REACHED — LIMITE DE CPU DEL METODO
  !!
  !! - Con tiempo cero se recupera el limite original de evaluaciones

  LOGICAL FUNCTION CPU_LIMIT_REACHED()
    REAL(double_precision) :: current_time


    CPU_LIMIT_REACHED = .FALSE.

    IF (max_cpu_seconds <= 0.0_double_precision) RETURN

    CALL CPU_TIME(current_time)

    CPU_LIMIT_REACHED = (current_time - start_time >= max_cpu_seconds)

  END FUNCTION

  !!! SEARCH_LIMIT_REACHED — COMPROBACION DEL CRITERIO DE PARADA
  !!
  !! - Si max_cpu_seconds > 0, comprueba si se ha alcanzado el limite de CPU del metodo
  !!
  !! - En caso contrario, comprueba si se ha alcanzado el maximo de evaluaciones

  LOGICAL FUNCTION SEARCH_LIMIT_REACHED()
    IF (max_cpu_seconds > 0.0_double_precision) THEN
      SEARCH_LIMIT_REACHED = CPU_LIMIT_REACHED()

    ELSE
      SEARCH_LIMIT_REACHED = (evaluations >= max_evaluations)
      
    ENDIF

  END FUNCTION


  !!! RECORD_SOLUTION — REGISTRO DE CANDIDATOS FACTIBLES
  !!
  !! - Comprueba la cobertura, calcula el coste e incrementa el contador de evaluaciones
  !!
  !! - Actualiza el mejor cubrimiento si mejora su coste, aunque el metodo no acepte el candidato
  !!
  !! - Escribe la evaluacion, la CPU transcurrida y los costes del candidato y del mejor cubrimiento

  SUBROUTINE RECORD_SOLUTION(X)
    LOGICAL, INTENT(IN) :: X(:)

    INTEGER :: ncol(nrows)

    REAL(double_precision) :: Z, current_time


    CALL COMPUTE_COVERAGE(X, ncol)

    Z = COST(X)

    CALL CPU_TIME(current_time)

    IF (evaluations > 0 .AND. max_cpu_seconds > 0.0_double_precision) THEN
      IF (current_time - start_time >= max_cpu_seconds) RETURN

    ENDIF

    evaluations = evaluations + 1

    IF (Z < best_cost) THEN
      best_cost     = Z
      best_solution = X

    ENDIF

    WRITE(trace_unit, '(I0,A,ES23.15,A,ES23.15,A,ES23.15)') &
      evaluations, ',', current_time - start_time, ',', Z, ',', best_cost

  ENDSUBROUTINE


  !!! RANDOMIZED_CONSTRUCT — CONSTRUCCION ALEATORIA POR ESCASEZ
  !!
  !! - Completa una seleccion vacia o parcial sin podar columnas
  !!
  !! - Pondera cada fila descubierta por row_degree(i)**(-scarcity_beta) y divide la ganancia por C(j)
  !!
  !! - Con alpha = 0 elige la maxima puntuacion; con alpha > 0 sortea entre los candidatos de la RCL
  !!
  !! - La RCL admite puntuaciones positivas que alcanzan vmax - alpha*(vmax - vmin)
  !!
  !! - Actualiza las ganancias al cubrir filas; con beta = 0 y alpha = 0 recupera el criterio de G2var

  SUBROUTINE RANDOMIZED_CONSTRUCT(X, alpha)
    LOGICAL, INTENT(INOUT) :: X(:)

    REAL(double_precision), INTENT(IN) :: alpha

    INTEGER :: ncol(nrows), i, j, k, pos, q, nrcl, rcl(ncols)

    REAL(double_precision) :: gain(ncols), weights(nrows), v(ncols), vmax, vmin, threshold

    LOGICAL :: m(nrows), n(ncols)


    CALL COMPUTE_COVERAGE(X, ncol)

    m       = ncol == 0
    n       = .NOT. X
    weights = REAL(row_degree, double_precision)**(-scarcity_beta)
    gain    = 0.0_double_precision

    DO i = 1, nrows
      IF (.NOT. m(i)) CYCLE

      DO pos = row_ptr(i), row_ptr(i + 1) - 1
        j       = row_col_idx(pos)
        gain(j) = gain(j) + weights(i)

      ENDDO

    ENDDO

    DO WHILE (ANY(m))
      v = gain / C

      WHERE (.NOT. n .OR. gain <= 1.0E-12_double_precision) v = -1.0_double_precision

      k    = MAXLOC(v, DIM = 1)
      vmax = v(k)

      IF (alpha > 0.0_double_precision) THEN
        vmin      = MINVAL(v, MASK = v > 0.0_double_precision)
        threshold = vmax - alpha * (vmax - vmin)
        nrcl      = 0

        DO j = 1, ncols
          IF (v(j) < threshold .OR. v(j) <= 0.0_double_precision) CYCLE
          nrcl      = nrcl + 1
          rcl(nrcl) = j

        ENDDO

        k = rcl(RANDOM_INDEX(nrcl))

      ENDIF

      X(k) = .TRUE.
      n(k) = .FALSE.

      DO pos = col_ptr(k), col_ptr(k + 1) - 1
        i = col_row_idx(pos)

        IF (.NOT. m(i)) CYCLE

        DO q = row_ptr(i), row_ptr(i + 1) - 1
          j       = row_col_idx(q)
          gain(j) = gain(j) - weights(i)

        ENDDO

        m(i) = .FALSE.

      ENDDO

    ENDDO

  ENDSUBROUTINE


  !!! LOCAL_SEARCH — BUSQUEDA LOCAL EN DOS ENTORNOS RESTRINGIDOS
  !!
  !! - Parte de un cubrimiento factible y previamente podado
  !!
  !! - Entorno 1: retira una columna seleccionada, repara con G2var y poda
  !!
  !! - Entorno 2: inserta una columna y poda; prioriza la cobertura unica por unidad de coste
  !!
  !! - Acepta la primera mejora y vuelve al entorno 1
  !!
  !! - Los limites de candidatos, barridos y evaluaciones no permiten certificar un optimo local
  !!   exhaustivo

  SUBROUTINE LOCAL_SEARCH(X)
    LOGICAL, INTENT(INOUT) :: X(:)

    LOGICAL :: Y(ncols), improved

    INTEGER :: ncol(nrows), sweep, neighborhood, tested, j, k, i, pos

    REAL(double_precision) :: priority(ncols), Z


    neighborhood = 1

    DO sweep = 1, local_sweeps
      IF (SEARCH_LIMIT_REACHED()) EXIT

      Z        = COST(X)
      improved = .FALSE.
      priority = 0.0_double_precision

      IF (neighborhood == 1) THEN
        WHERE (X) priority = C

      ELSE
        CALL COMPUTE_COVERAGE(X, ncol)

        DO i = 1, nrows
          IF (ncol(i) /= 1) CYCLE

          DO pos = row_ptr(i), row_ptr(i + 1) - 1
            j = row_col_idx(pos)

            IF (.NOT. X(j)) priority(j) = priority(j) + 1.0_double_precision / C(j)

          ENDDO

        ENDDO

      ENDIF

      DO tested = 1, MIN(local_candidates, ncols)
        IF (SEARCH_LIMIT_REACHED()) EXIT

        k = MAXLOC(priority, DIM = 1)

        IF (priority(k) <= 0.0_double_precision) EXIT

        priority(k) = -1.0_double_precision
        Y           = X
        Y(k)        = .NOT. Y(k)

        IF (neighborhood == 1) CALL GREEDY_CONSTRUCT(2, Y)

        CALL REMOVE_REDUNDANT(Y)
        CALL RECORD_SOLUTION(Y)

        IF (CPU_LIMIT_REACHED()) EXIT

        IF (COST(Y) < Z - 1.0E-9_double_precision) THEN
          X        = Y
          improved = .TRUE.

          EXIT

        ENDIF

      ENDDO

      IF (improved) THEN
        neighborhood = 1

      ELSE IF (neighborhood == 1) THEN
        neighborhood = 2

      ELSE
        EXIT

      ENDIF

    ENDDO

  ENDSUBROUTINE


  !!! SHAKE — PERTURBACION POR ELIMINACION DE COLUMNAS
  !!
  !! - Retira hasta k columnas seleccionadas en X, mediante muestreo sin reemplazo
  !!
  !! - La seleccion resultante puede ser infactible; la reparacion se realiza fuera de la rutina

  SUBROUTINE SHAKE(X, k)
    LOGICAL, INTENT(INOUT) :: X(:)

    INTEGER, INTENT(IN) :: k

    INTEGER :: selected(ncols), num, i, j, pos


    num = 0

    DO j = 1, ncols
      IF (.NOT. X(j)) CYCLE

      num           = num + 1
      selected(num) = j

    ENDDO

    DO i = 1, MIN(k, num)
      pos           = i - 1 + RANDOM_INDEX(num - i + 1)
      j             = selected(pos)
      selected(pos) = selected(i)
      selected(i)   = j
      X(j)          = .FALSE.

    ENDDO

  ENDSUBROUTINE


  !!! GENERATE_NEIGHBOR — GENERACION DE VECINO FACTIBLE
  !!
  !! - Copia X en Y y perturba la copia con SHAKE
  !!
  !! - Repara Y mediante RANDOMIZED_CONSTRUCT con rcl_alpha y elimina redundantes
  !!
  !! - Devuelve Y sin modificar la solucion de partida X

  SUBROUTINE GENERATE_NEIGHBOR(X, Y, k)
    LOGICAL, INTENT(IN) :: X(:)
    INTEGER, INTENT(IN) :: k

    LOGICAL, INTENT(OUT) :: Y(:)


    Y = X

    CALL SHAKE(Y, k)
    CALL RANDOMIZED_CONSTRUCT(Y, rcl_alpha)
    CALL REMOVE_REDUNDANT(Y)

  ENDSUBROUTINE


  !!! TABU_SEARCH — BUSQUEDA TABU CON MOVIMIENTOS COMPUESTOS
  !!
  !! - Examina los cambios de columna producidos por la perturbacion, la reparacion y la poda
  !!
  !! - Aplica tenencia tabu y permite la aspiracion si mejora el mejor cubrimiento registrado
  !!
  !! - Penaliza la frecuencia de cambio al puntuar los movimientos admisibles
  !!
  !! - Si no hay un movimiento admisible, avanza una iteracion sin mover la solucion actual

  SUBROUTINE TABU_SEARCH(X)
    LOGICAL, INTENT(INOUT) :: X(:)

    LOGICAL :: Y(ncols), chosen(ncols), changed(ncols), found, admissible

    INTEGER :: tabu_until(ncols), frequency(ncols), iter, tested, duration, stall, k
	
    INTEGER, PARAMETER :: diversify_after = 10

    REAL(double_precision) :: score, chosen_score, Z, previous_best

    
    tabu_until = 0
    frequency  = 0
    iter       = 0
    stall      = 0

    DO WHILE (.NOT. SEARCH_LIMIT_REACHED())
      iter          = iter + 1
      found         = .FALSE.
      chosen_score  = HUGE(1.0_double_precision)
      previous_best = best_cost

      DO tested = 1, tabu_candidates
        IF (SEARCH_LIMIT_REACHED()) EXIT

        ! Aumenta la perturbacion tras diez iteraciones sin mejora
		
        IF (stall >= diversify_after) THEN
          k = 1 + RANDOM_INDEX(3)
		  
        ELSE
          k = RANDOM_INDEX(2)
		  
        ENDIF
		
        CALL GENERATE_NEIGHBOR(X, Y, k)

        changed    = X .NEQV. Y
		
        ! Descarta vecinos identicos antes de evaluar su coste
		
        IF (.NOT. ANY(changed)) CYCLE
		
        Z          = COST(Y)
        admissible = .NOT. ANY((.NOT. X) .AND. Y .AND. (tabu_until >= iter))

        IF (Z < best_cost - 1.0E-9_double_precision) admissible = .TRUE.

        CALL RECORD_SOLUTION(Y)

        IF (CPU_LIMIT_REACHED()) EXIT

        IF (.NOT. admissible) CYCLE

        score = Z + frequency_weight * MAXVAL(C) * &
          REAL(SUM(frequency, MASK = changed), double_precision) / REAL(iter, double_precision)

        IF (score < chosen_score) THEN
          chosen_score = score
          chosen       = Y
          found        = .TRUE.

        ENDIF

      ENDDO

      IF (found) THEN
        changed  = X .NEQV. chosen
        duration = tabu_tenure + MIN(tabu_tenure, stall / 10) + RANDOM_INDEX(3) - 1

        ! Impide temporalmente reinsertar las columnas retiradas
		
        WHERE (X .AND. (.NOT. chosen)) tabu_until = iter + duration
		
        WHERE (changed) frequency = frequency + 1

        X = chosen

      ENDIF

      stall = stall + 1

      IF (best_cost < previous_best - 1.0E-9_double_precision) stall = 0

    ENDDO

    X = best_solution

  ENDSUBROUTINE


  !!! GRASP — GRASP REACTIVO
  !!
  !! - Reinicia la construccion desde vacio, selecciona con RCL, poda y aplica busqueda local
  !!
  !! - Adapta las probabilidades de cinco niveles de alpha segun sus costes medios
  !!
  !! - Reserva un 10% de probabilidad total para exploracion uniforme

  SUBROUTINE GRASP(X)
    LOGICAL, INTENT(INOUT) :: X(:)

    REAL(double_precision) :: alphas(5), totals(5), probabilities(5), quality(5), u, accum

    INTEGER :: uses(5), iter, a, h


    alphas        = [0.0_double_precision, 0.05_double_precision, rcl_alpha, 0.30_double_precision, 0.50_double_precision]
    totals        = 0.0_double_precision
    probabilities = 0.2_double_precision
    uses          = 0
    iter          = 0

    DO WHILE (.NOT. SEARCH_LIMIT_REACHED())
      iter = iter + 1
      a    = MIN(iter, 5)

      IF (iter > 5) THEN
        u     = UNIFORM()
        accum = 0.0_double_precision
        a     = 5

        DO h = 1, 5
          accum = accum + probabilities(h)

          IF (u > accum) CYCLE

          a = h

          EXIT

        ENDDO

      ENDIF

      X = .FALSE.

      CALL RANDOMIZED_CONSTRUCT(X, alphas(a))
      CALL REMOVE_REDUNDANT(X)
      CALL RECORD_SOLUTION(X)

      IF (CPU_LIMIT_REACHED()) EXIT

      CALL LOCAL_SEARCH(X)

      totals(a) = totals(a) + COST(X)
      uses(a)   = uses(a) + 1

      IF (MOD(iter, 10) /= 0) CYCLE

      DO h = 1, 5
        quality(h) = 1.0_double_precision

        IF (uses(h) > 0) quality(h) = (best_cost / (totals(h) / uses(h)))**4

      ENDDO

      probabilities = 0.02_double_precision + 0.9_double_precision * quality / SUM(quality)

    ENDDO

    X = best_solution

  ENDSUBROUTINE


  !!! VARIABLE_NEIGHBORHOOD_SEARCH — BUSQUEDA EN ENTORNO VARIABLE GENERAL (GVNS)
  !!
  !! - Perturba con k eliminaciones, repara con RCL, poda y aplica busqueda local
  !!
  !! - Si mejora, acepta y vuelve a k = 1; si no, aumenta k y reinicia el ciclo al superar k_max
  !!
  !! - El parametro k indica la intensidad antes de reparar, no la distancia final entre soluciones

  SUBROUTINE VARIABLE_NEIGHBORHOOD_SEARCH(X)
    LOGICAL, INTENT(INOUT) :: X(:)

    LOGICAL :: Y(ncols)

    INTEGER :: k


    CALL LOCAL_SEARCH(X)
	
    k = 1

    DO WHILE (.NOT. SEARCH_LIMIT_REACHED())
      CALL GENERATE_NEIGHBOR(X, Y, k)
      CALL RECORD_SOLUTION(Y)

      IF (CPU_LIMIT_REACHED()) EXIT

      CALL LOCAL_SEARCH(Y)

      IF (COST(Y) < COST(X) - 1.0E-9_double_precision) THEN
        X = Y
        k = 1

      ELSE
        k = k + 1
        IF (k > k_max) k = 1

      ENDIF

    ENDDO

    X = best_solution

  ENDSUBROUTINE


  !!! DUAL_BOUND — COTA INFERIOR DUAL
  !!
  !! - Asigna a cada fila el minimo coste residual de las columnas que la cubren, truncado a cero por
  !!   debajo
  !!
  !! - Actualiza los costes residuales para construir multiplicadores duales factibles
  !!
  !! - Devuelve la suma con un margen numerico; no certifica el optimo de la relajacion lineal

  REAL(double_precision) FUNCTION DUAL_BOUND()
    REAL(double_precision) :: residual(ncols), value

    INTEGER :: i, j, pos


    residual   = C
    DUAL_BOUND = 0.0_double_precision

    DO i = 1, nrows
      value      = MINVAL(residual(row_col_idx(row_ptr(i):row_ptr(i + 1) - 1)))
      value      = MAX(0.0_double_precision, value)

      DUAL_BOUND = DUAL_BOUND + value

      DO pos = row_ptr(i), row_ptr(i + 1) - 1
        j           = row_col_idx(pos)
        residual(j) = residual(j) - value

      ENDDO

    ENDDO

    DUAL_BOUND = MAX(0.0_double_precision, DUAL_BOUND - 1.0E-10_double_precision * (1.0_double_precision + SUM(C)))

  END FUNCTION


  SUBROUTINE MERGESORT(v, n, sol)

    ! Algoritmo de ordenación de complejidad O(n log(n)); se divide el conjunto en pares

      IMPLICIT NONE

      ! v: Vector que se va a ordenar
      ! n: Tamaño del vector que se va a ordenar
      ! sol: Índices que dejan v ordenado; hay que liberar el vector después de usarlo

      INTEGER, INTENT(IN) :: n
      DOUBLE PRECISION, INTENT(IN) :: v(n) ! Se usa DOUBLE PRECISION para ordenar también los costes en DEL_RED
	  
      INTEGER, INTENT(OUT) :: sol(n)

      INTEGER, ALLOCATABLE :: aux(:) ! Vector auxiliar para fusionar los bloques sin sobrescribir datos pendientes
	  
      INTEGER :: ancho, inicio, mitad, fin, a, b, k


      ALLOCATE(aux(n)) ! Se reserva memoria una sola vez para todo el algoritmo

      DO k = 1, n
          sol(k) = k ! Índices originales
		  
      ENDDO

      ancho = 1 ! Tamaño de los bloques ya ordenados; para bloques de tamaño 1 la ordenación es trivial

      DO WHILE (ancho < n) ! Si un bloque abarca todo el vector, este ya está ordenado

          inicio = 1 ! Primera posición del par de bloques actual

          DO WHILE (inicio <= n) ! Se recorren todos los pares de bloques contiguos

              mitad = MIN(inicio + ancho - 1, n) ! Última posición del bloque izquierdo
              fin   = MIN(inicio + 2 * ancho - 1, n) ! Última posición del bloque derecho; el último bloque puede ser más corto o no existir

              ! Fusiona los bloques izquierdo y derecho en aux

              a = inicio ! Posición en el bloque izquierdo
              b = mitad + 1 ! Posición en el bloque derecho
              k = inicio ! Posición en aux

              DO WHILE (a <= mitad .AND. b <= fin) ! Se fusionan los bloques

                  IF (v(sol(a)) >= v(sol(b))) THEN ! En caso de empate se conserva el de la izquierda; el orden decreciente evita intercambios innecesarios
                      aux(k) = sol(a)
                      a      = a + 1
					  
                  ELSE
                      aux(k) = sol(b)
                      b      = b + 1
					  
                  ENDIF

                  k = k + 1

              ENDDO

              ! Se copian los elementos restantes que no se pudieron comparar

              DO WHILE (a <= mitad)

                  aux(k) = sol(a)
                  a      = a + 1
                  k      = k + 1

              ENDDO

              DO WHILE (b <= fin)
                  aux(k) = sol(b)
                  b      = b + 1
                  k      = k + 1
				  
              ENDDO

              inicio = inicio + 2 * ancho ! Siguiente par de bloques

          ENDDO

          ! Se copia en sol el resultado de la fusión

          DO k = 1, n
              sol(k) = aux(k) ! Se prefiere copiar enteros a reservar memoria; en otra versión
              ! se reservaba mucha memoria
			  
          ENDDO

          ancho = 2 * ancho ! Se duplica el tamaño de los bloques ordenados

      ENDDO

      DEALLOCATE(aux)

  ENDSUBROUTINE MERGESORT


  SUBROUTINE READ_DATA2(file, CSR, r_index, CSC, c_index, n_CSR, m_CSC, c) ! Se leen los datos en el formato dado y se almacenan en CSC y CSR. Al final no fue necesario, pero se guarda por si es necesario.

    ! Primera pasada para obtener los tamaños; se vuelve al inicio y se leen las filas en CSR
    ! Las columnas en CSC se construyen en memoria a partir de CSR, sin releer el archivo

    ! Formato: n_CSR, m_CSC, los m_CSC costes y, por cada fila, el número k de variables y sus k índices

    IMPLICIT NONE

    CHARACTER(LEN=*), INTENT(IN) :: file ! Nombre del archivo
	
    INTEGER, ALLOCATABLE, INTENT(OUT) :: CSR(:), r_index(:), CSC(:), c_index(:) ! Variables de cada fila y posición de inicio de cada una; lo mismo para las columnas
    INTEGER, INTENT(OUT) :: n_CSR, m_CSC ! Número de filas y de columnas, respectivamente
	
    DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: c(:) ! Costes c_j

    INTEGER :: u, ios, i, j, k, t, nnz, dummy_int
	
    DOUBLE PRECISION :: dummy_double
	
    INTEGER, ALLOCATABLE :: ncolj(:) ! Número de filas que cubre cada columna


    OPEN(NEWUNIT=u, FILE=file, STATUS='OLD', ACTION='READ', IOSTAT=ios)

    IF (ios /= 0) THEN ! Si no se puede abrir el archivo
        WRITE(*,*) 'Error: the file can not be opened ', file
        STOP
		
    ENDIF

    ! Primera pasada para obtener los tamaños

    READ(u,*) n_CSR, m_CSC

    ALLOCATE(c(m_CSC))
	
    READ(u,*) (c(j), j = 1, m_CSC) ! Se leen los costes

    ALLOCATE(r_index(n_CSR + 1))
	
    nnz = 0

    DO i = 1, n_CSR
        READ(u,*) k, (dummy_int, t = 1, k) ! Se lee el tamaño de la fila i y se omiten sus k índices en un solo READ por si comparten línea
        nnz = nnz + k
		
    ENDDO

    ! Se vuelve al inicio para la segunda pasada; REWIND no presenta en Windows los problemas de tellg/seekg

    REWIND(u)

    READ(u,*) dummy_int, dummy_int ! Se omiten n_CSR y m_CSC
    READ(u,*) (dummy_double, j = 1, m_CSC) ! Se omiten los costes; se usa DOUBLE PRECISION para admitir valores con decimales

    ALLOCATE(CSR(nnz))
    ALLOCATE(ncolj(m_CSC))
	
    ncolj      = 0
    r_index(1) = 1 ! Los índices de Fortran empiezan en 1

    DO i = 1, n_CSR
        READ(u,*) k, (CSR(r_index(i) + t - 1), t = 1, k) ! La fila i va de r_index(i) a r_index(i+1) - 1
		
        r_index(i + 1) = r_index(i) + k

        DO t = r_index(i), r_index(i + 1) - 1
            ncolj(CSR(t)) = ncolj(CSR(t)) + 1 ! Una fila más para esa columna
			
        ENDDO
		
    ENDDO

    CLOSE(u)

    ! Construcción por columnas sin releer el archivo

    ALLOCATE(c_index(m_CSC + 1))
	
    c_index(1) = 1

    DO j = 1, m_CSC
        c_index(j + 1) = c_index(j) + ncolj(j)
		
    ENDDO

    ALLOCATE(CSC(nnz))
	
    ncolj = 0

    DO i = 1, n_CSR
        DO t = r_index(i), r_index(i + 1) - 1
            j = CSR(t)
			
            CSC(c_index(j) + ncolj(j)) = i
			
            ncolj(j) = ncolj(j) + 1
			
        ENDDO
		
    ENDDO

    DEALLOCATE(ncolj) ! Ya no se necesita

  ENDSUBROUTINE READ_DATA2


  SUBROUTINE OGrow2R(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, v_chosen, n_chosen, opt, time) ! Algoritmo constructivo

    ! Algoritmo voraz por filas ordenadas con eliminación de redundantes

    ! Primero se cuenta cuántas variables cubren cada fila

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:) ! Datos en los formatos respectivos
    INTEGER, INTENT(IN) :: n_CSR, m_CSC, r_index(:), c_index(:) ! Número de filas y de columnas, respectivamente
	
    DOUBLE PRECISION, INTENT(IN) :: c(:) ! Costes c_j
	
    INTEGER, ALLOCATABLE, INTENT(OUT) :: v_chosen(:) ! Variables de la solución
    INTEGER, INTENT(OUT) :: n_chosen ! Número de variables de la solución
	
    DOUBLE PRECISION, INTENT(OUT) :: opt, time ! Se devuelven las variables elegidas, el valor objetivo y el tiempo de ejecución
	
    INTEGER :: i, j, k, s ! Índices de los bucles
    INTEGER :: covered, current_i ! Contador de filas ya cubiertas e índice de la fila actual
    INTEGER :: i_chosen, j_chosen
	
    DOUBLE PRECISION :: t_inicio, t_fin ! Tiempos de CPU inicial y final
	
    INTEGER, ALLOCATABLE :: vars_in_rows(:), ordered_rows(:)
    INTEGER, ALLOCATABLE :: var_col(:) ! Número de filas descubiertas que cubre cada variable; se actualiza al cubrir filas
	
    LOGICAL, ALLOCATABLE :: covered_row(:) ! Indica qué filas se han cubierto durante la ejecución
    LOGICAL, ALLOCATABLE :: j_work(:) ! Variables seleccionadas


    CALL CPU_TIME(t_inicio) ! Inicio de la medición del tiempo

    opt       = 0.0D0
    n_chosen  = 0
    covered   = 0
    current_i = 1

    ALLOCATE(vars_in_rows(n_CSR))
    ALLOCATE(ordered_rows(n_CSR))
    ALLOCATE(var_col(m_CSC))
    ALLOCATE(covered_row(n_CSR))
    ALLOCATE(j_work(m_CSC))

    covered_row = .FALSE.
    j_work      = .FALSE.

    ! Se cuenta cuántas variables cubren cada fila

    DO i = 1, n_CSR

        vars_in_rows(i) = r_index(i+1) - r_index(i)

        IF (vars_in_rows(i) == 0) THEN ! Si ninguna variable cubre la fila
            WRITE(*,*) 'Infeasible problem: row ', i, ' has no variables.'
            STOP
			
        ENDIF

    ENDDO

    DO j = 1, m_CSC

        var_col(j) = c_index(j+1) - c_index(j) ! Al principio no hay ninguna fila cubierta

    ENDDO

    ! Se ordena de mayor a menor mediante MERGESORT

    CALL MERGESORT(DBLE(-vars_in_rows), n_CSR, ordered_rows) ! Complejidad O(n log(n)); se ordenan los valores negados para obtener el orden creciente original

    DO WHILE (covered < n_CSR)

        ! La siguiente fila descubierta en el orden es la que tiene menos variables

        DO WHILE (covered_row(ordered_rows(current_i)))
            current_i = current_i + 1 ! Se salta la fila si ya está cubierta
			
        ENDDO

        i_chosen = ordered_rows(current_i)

        ! Se añade una variable

        j_chosen = CSR(r_index(i_chosen))

        DO k = r_index(i_chosen) + 1, r_index(i_chosen + 1) - 1

            j = CSR(k)

            IF (c(j_chosen) / DBLE(var_col(j_chosen)) > c(j) / DBLE(var_col(j))) THEN ! En caso de empate se conserva la primera encontrada
                j_chosen = j
				
            ENDIF

        ENDDO

        j_work(j_chosen) = .TRUE.
		
        opt      = opt + c(j_chosen)
        n_chosen = n_chosen + 1

        DO k = c_index(j_chosen), c_index(j_chosen + 1) - 1

            i = CSC(k) ! Fila i cubierta por j_chosen

            IF (.NOT. covered_row(i)) THEN ! Se comprueba si la fila ya estaba cubierta

                covered_row(i) = .TRUE.
                covered = covered + 1

                DO s = r_index(i), r_index(i + 1) - 1 ! Se descuenta una fila de cada variable que la cubre
                    var_col(CSR(s)) = var_col(CSR(s)) - 1
					
                ENDDO

            ENDIF

        ENDDO

    ENDDO

    ! Se guardan las variables seleccionadas

    ALLOCATE(v_chosen(n_chosen))

    k = 0

    DO j = 1, m_CSC
        IF (j_work(j)) THEN
            k = k + 1
            v_chosen(k) = j
			
        ENDIF
		
    ENDDO

    ! Eliminación de redundantes

    CALL DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, opt) ! Se eliminan las variables redundantes

    CALL CPU_TIME(t_fin) ! Fin de la medición del tiempo
	
    time = t_fin - t_inicio

    DEALLOCATE(vars_in_rows)
    DEALLOCATE(ordered_rows)
    DEALLOCATE(var_col)
    DEALLOCATE(covered_row)
    DEALLOCATE(j_work)

  ENDSUBROUTINE OGrow2R


  SUBROUTINE Grow2R(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, v_chosen, n_chosen, opt, time)

    ! Igual que OGrow2R, pero sin ordenar las filas; en cada paso se recorren todas para buscar la fila descubierta
    ! con menos variables; solo se usa para comparar tiempos con OGrow2R

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:)
    INTEGER, INTENT(IN) :: n_CSR, m_CSC, r_index(:), c_index(:)
	
    DOUBLE PRECISION, INTENT(IN) :: c(:)
	
    INTEGER, ALLOCATABLE, INTENT(OUT) :: v_chosen(:)
    INTEGER, INTENT(OUT) :: n_chosen
	
    DOUBLE PRECISION, INTENT(OUT) :: opt, time
	
    INTEGER :: i, j, k, s
    INTEGER :: covered, nota
    INTEGER :: i_chosen, j_chosen
	
    DOUBLE PRECISION :: t_inicio, t_fin
	
    INTEGER, ALLOCATABLE :: vars_in_rows(:)
    INTEGER, ALLOCATABLE :: var_col(:) ! Número de filas descubiertas que cubre cada variable
    LOGICAL, ALLOCATABLE :: covered_row(:)
    LOGICAL, ALLOCATABLE :: j_work(:)


    CALL CPU_TIME(t_inicio)

    opt      = 0.0D0
    n_chosen = 0
    covered  = 0

    ALLOCATE(vars_in_rows(n_CSR))
    ALLOCATE(var_col(m_CSC))
    ALLOCATE(covered_row(n_CSR))
    ALLOCATE(j_work(m_CSC))

    covered_row = .FALSE.
    j_work      = .FALSE.

    DO i = 1, n_CSR
        vars_in_rows(i) = r_index(i+1) - r_index(i)
		
    ENDDO

    DO j = 1, m_CSC
        var_col(j) = c_index(j+1) - c_index(j)
		
    ENDDO

    DO WHILE (covered < n_CSR)

        nota     = m_CSC + 1 ! Valor imposible, pues una fila tiene como máximo m_CSC variables
        i_chosen = -1

        DO i = 1, n_CSR

            IF (covered_row(i)) CYCLE

            IF (vars_in_rows(i) < nota) THEN ! En caso de empate se conserva la primera encontrada
                nota     = vars_in_rows(i)
                i_chosen = i
				
            ENDIF

        ENDDO

        ! A partir de aquí se procede igual que en OGrow2R

        j_chosen = CSR(r_index(i_chosen))

        DO k = r_index(i_chosen) + 1, r_index(i_chosen + 1) - 1

            j = CSR(k)

            IF (c(j_chosen) / DBLE(var_col(j_chosen)) > c(j) / DBLE(var_col(j))) THEN
                j_chosen = j
				
            ENDIF

        ENDDO

        j_work(j_chosen) = .TRUE.
		
        opt      = opt + c(j_chosen)
        n_chosen = n_chosen + 1

        DO k = c_index(j_chosen), c_index(j_chosen + 1) - 1

            i = CSC(k)

            IF (.NOT. covered_row(i)) THEN

                covered_row(i) = .TRUE.
                covered = covered + 1

                DO s = r_index(i), r_index(i + 1) - 1 ! Se descuenta una fila de cada variable que la cubre
                    var_col(CSR(s)) = var_col(CSR(s)) - 1
					
                ENDDO

            ENDIF

        ENDDO

    ENDDO

    ALLOCATE(v_chosen(n_chosen))

    k = 0

    DO j = 1, m_CSC
        IF (j_work(j)) THEN
            k = k + 1
            v_chosen(k) = j
			
        ENDIF
		
    ENDDO

    CALL DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, opt)

    CALL CPU_TIME(t_fin)
	
    time = t_fin - t_inicio

    DEALLOCATE(vars_in_rows)
    DEALLOCATE(var_col)
    DEALLOCATE(covered_row)
    DEALLOCATE(j_work)

  ENDSUBROUTINE Grow2R


  SUBROUTINE G2varR(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, v_chosen, n_chosen, opt, time)

    ! Voraz por variables 2 con eliminación de redundantes; se elige la variable con mayor cociente var_col_j / c_j hasta
    ! cubrir todas las filas

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:)
    INTEGER, INTENT(IN) :: n_CSR, m_CSC, r_index(:), c_index(:)
	
    DOUBLE PRECISION, INTENT(IN) :: c(:)
	
    INTEGER, ALLOCATABLE, INTENT(OUT) :: v_chosen(:)
    INTEGER, INTENT(OUT) :: n_chosen
	
    DOUBLE PRECISION, INTENT(OUT) :: opt, time
	
    INTEGER :: i, j, k, s
    INTEGER :: covered, j_chosen
	
    DOUBLE PRECISION :: t_inicio, t_fin
    DOUBLE PRECISION :: nota, nota_j
	
    INTEGER, ALLOCATABLE :: var_col(:) ! Número de filas descubiertas que cubre cada variable
	
    LOGICAL, ALLOCATABLE :: covered_row(:)
    LOGICAL, ALLOCATABLE :: j_work(:)


    CALL CPU_TIME(t_inicio)

    opt      = 0.0D0
    n_chosen = 0
    covered  = 0

    ALLOCATE(var_col(m_CSC))
    ALLOCATE(covered_row(n_CSR))
    ALLOCATE(j_work(m_CSC))

    covered_row = .FALSE.
    j_work      = .FALSE.

    DO j = 1, m_CSC
        var_col(j) = c_index(j+1) - c_index(j)
		
    ENDDO

    DO WHILE (covered < n_CSR)

        nota     = -1.0D0 ! Valor inferior a cualquier puntuación posible
        j_chosen = -1

        DO j = 1, m_CSC

            IF (j_work(j)) CYCLE

            nota_j = DBLE(var_col(j)) / c(j)

            IF (nota_j > nota) THEN ! En caso de empate se conserva la primera encontrada
                nota     = nota_j
                j_chosen = j
				
            ENDIF

        ENDDO

        j_work(j_chosen) = .TRUE.
		
        opt      = opt + c(j_chosen)
        n_chosen = n_chosen + 1

        DO k = c_index(j_chosen), c_index(j_chosen + 1) - 1

            i = CSC(k)

            IF (.NOT. covered_row(i)) THEN

                covered_row(i) = .TRUE.
                covered = covered + 1

                DO s = r_index(i), r_index(i + 1) - 1 ! Se descuenta una fila de cada variable que la cubre
                    var_col(CSR(s)) = var_col(CSR(s)) - 1
					
                ENDDO

            ENDIF

        ENDDO

    ENDDO

    ALLOCATE(v_chosen(n_chosen))

    k = 0

    DO j = 1, m_CSC
        IF (j_work(j)) THEN
            k = k + 1
            v_chosen(k) = j
			
        ENDIF
    ENDDO

    CALL DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, opt)

    CALL CPU_TIME(t_fin)
	
    time = t_fin - t_inicio

    DEALLOCATE(var_col)
    DEALLOCATE(covered_row)
    DEALLOCATE(j_work)

  ENDSUBROUTINE G2varR


  SUBROUTINE DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, opt) ! Eliminación de variables redundantes

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSC(:), c_index(:), n_CSR
    DOUBLE PRECISION, INTENT(IN) :: c(:)
	
    INTEGER, ALLOCATABLE, INTENT(INOUT) :: v_chosen(:) ! Solución de entrada que se devuelve sin las variables redundantes
    INTEGER, INTENT(INOUT) :: n_chosen
	
    DOUBLE PRECISION, INTENT(INOUT) :: opt

    INTEGER :: i, j, k, p, t
	
    INTEGER, ALLOCATABLE :: ncol(:) ! ncol(i) cuenta cuántas variables de la solución cubren la fila i
    INTEGER, ALLOCATABLE :: orden(:)
    INTEGER, ALLOCATABLE :: aux(:)
	
    DOUBLE PRECISION, ALLOCATABLE :: cs(:) ! Costes de las variables seleccionadas
	
    LOGICAL, ALLOCATABLE :: quitada(:) ! quitada(p) = .TRUE. si se ha retirado v_chosen(p)
    LOGICAL :: sobra ! Indica si j es redundante

    ALLOCATE(ncol(n_CSR))
    ALLOCATE(orden(n_chosen))
    ALLOCATE(cs(n_chosen))
    ALLOCATE(quitada(n_chosen))

    ncol = 0
    quitada = .FALSE.

    DO k = 1, n_chosen
        j = v_chosen(k)
		
        DO t = c_index(j), c_index(j + 1) - 1
            ncol(CSC(t)) = ncol(CSC(t)) + 1
			
        ENDDO
		
    ENDDO

    DO k = 1, n_chosen
        cs(k) = c(v_chosen(k))
		
    ENDDO

    CALL MERGESORT(cs, n_chosen, orden) ! De mayor a menor coste

    DO k = 1, n_chosen

        p = orden(k) ! Posición en la solución
        j = v_chosen(p) ! Variable correspondiente a esa posición

        sobra = .TRUE.

        DO t = c_index(j), c_index(j + 1) - 1
            IF (ncol(CSC(t)) == 1) THEN ! Solo j cubre esa fila, así que no se puede retirar
                sobra = .FALSE.
                EXIT
				
            ENDIF
			
        ENDDO

        IF (sobra) THEN

            quitada(p) = .TRUE.
            opt        = opt - c(j)

            DO t = c_index(j), c_index(j + 1) - 1
                ncol(CSC(t)) = ncol(CSC(t)) - 1 ! Esas filas tienen una cobertura menos
				
            ENDDO

        ENDIF

    ENDDO

    ! Se compacta v_chosen excluyendo las variables retiradas

    ALLOCATE(aux(COUNT(.NOT. quitada)))

    i = 0

    DO p = 1, n_chosen
        IF (.NOT. quitada(p)) THEN
            i = i + 1
            aux(i) = v_chosen(p)
			
        ENDIF
		
    ENDDO

    n_chosen = i
	
    CALL MOVE_ALLOC(aux, v_chosen) ! v_chosen toma la memoria de aux sin copiar los datos

    DEALLOCATE(ncol)
    DEALLOCATE(orden)
    DEALLOCATE(cs)
    DEALLOCATE(quitada)

  ENDSUBROUTINE DEL_RED


  SUBROUTINE COMPLETE_SOL(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, ordered_rows, k_rcl, x, z)

    ! Reparación de un descendiente del algoritmo genético; se cubren las filas que x deja descubiertas como en OGrow2R y luego se
    ! eliminan las variables redundantes; con k_rcl > 1 se elige al azar entre las k_rcl mejores variables de la fila,
    ! lo que permite construir una población inicial variada

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:), r_index(:), c_index(:)
    INTEGER, INTENT(IN) :: n_CSR, m_CSC
	
    DOUBLE PRECISION, INTENT(IN) :: c(:)
	
    INTEGER, INTENT(IN) :: ordered_rows(:) ! Filas ordenadas de menor a mayor número de variables
    INTEGER, INTENT(IN) :: k_rcl ! Tamaño de la lista de candidatas
	
    LOGICAL, INTENT(INOUT) :: x(:)
    DOUBLE PRECISION, INTENT(OUT) :: z

    INTEGER :: i, j, k, s, t
    INTEGER :: covered, current_i, i_chosen, j_chosen, n_chosen, n_rcl
	
    INTEGER, ALLOCATABLE :: var_col(:)
    INTEGER, ALLOCATABLE :: v_chosen(:)
    INTEGER, ALLOCATABLE :: best_j(:)
	
    DOUBLE PRECISION, ALLOCATABLE :: best_r(:)
	
    LOGICAL, ALLOCATABLE :: covered_row(:)
	
    DOUBLE PRECISION :: ratio, u

    ALLOCATE(var_col(m_CSC))
    ALLOCATE(covered_row(n_CSR))
    ALLOCATE(best_j(k_rcl))
    ALLOCATE(best_r(k_rcl))


    covered_row = .FALSE.
    covered     = 0

    ! Filas que ya cubre x

    DO j = 1, m_CSC
        IF (x(j)) THEN
            DO t = c_index(j), c_index(j + 1) - 1
                IF (.NOT. covered_row(CSC(t))) THEN
                    covered_row(CSC(t)) = .TRUE.
                    covered             = covered + 1
					
                ENDIF
				
            ENDDO
			
        ENDIF
		
    ENDDO

    ! var_col solo cuenta las filas descubiertas

    var_col = 0

    DO i = 1, n_CSR
        IF (.NOT. covered_row(i)) THEN
            DO s = r_index(i), r_index(i + 1) - 1
                var_col(CSR(s)) = var_col(CSR(s)) + 1
				
            ENDDO
			
        ENDIF
		
    ENDDO

    current_i = 1

    DO WHILE (covered < n_CSR)

        DO WHILE (covered_row(ordered_rows(current_i)))
            current_i = current_i + 1
			
        ENDDO

        i_chosen = ordered_rows(current_i)

        ! Se conservan las k_rcl variables con menor cociente c_j / var_col_j

        best_j = 0
        best_r = HUGE(1.0D0)

        DO k = r_index(i_chosen), r_index(i_chosen + 1) - 1

            j     = CSR(k)
            ratio = c(j) / DBLE(var_col(j))

            IF (ratio < best_r(k_rcl)) THEN

                t = k_rcl

                DO WHILE (t > 1) ! Se desplazan una posición hacia abajo las candidatas con peor puntuación
                    IF (best_r(t - 1) <= ratio) EXIT
					
                    best_r(t) = best_r(t - 1)
                    best_j(t) = best_j(t - 1)
                    t         = t - 1
					
                ENDDO

                best_r(t) = ratio
                best_j(t) = j

            ENDIF

        ENDDO

        n_rcl = COUNT(best_j > 0)

        IF (n_rcl == 1) THEN
            j_chosen = best_j(1)
			
        ELSE
            CALL RANDOM_NUMBER(u)
			
            j_chosen = best_j(1 + INT(u * n_rcl)) ! Una de las n_rcl mejores candidatas, todas con la misma probabilidad
			
        ENDIF

        x(j_chosen) = .TRUE.

        DO k = c_index(j_chosen), c_index(j_chosen + 1) - 1

            i = CSC(k)

            IF (.NOT. covered_row(i)) THEN

                covered_row(i) = .TRUE.
                covered        = covered + 1

                DO s = r_index(i), r_index(i + 1) - 1
                    var_col(CSR(s)) = var_col(CSR(s)) - 1
					
                ENDDO

            ENDIF

        ENDDO

    ENDDO

    ! Se eliminan las variables redundantes con DEL_RED, que trabaja con una lista

    n_chosen = COUNT(x)
	
    ALLOCATE(v_chosen(n_chosen))

    k = 0
    z = 0.0D0

    DO j = 1, m_CSC
        IF (x(j)) THEN
            k = k + 1
            v_chosen(k) = j
            z = z + c(j)
			
        ENDIF
		
    ENDDO

    CALL DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, z)

    x = .FALSE.

    DO k = 1, n_chosen
        x(v_chosen(k)) = .TRUE.
		
    ENDDO

    DEALLOCATE(var_col)
    DEALLOCATE(covered_row)
    DEALLOCATE(best_j)
    DEALLOCATE(best_r)
    DEALLOCATE(v_chosen)

  ENDSUBROUTINE COMPLETE_SOL


  SUBROUTINE REPAIR_SCARCITY(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, beta, k_rcl, x, z)

    ! Reparación con el criterio de escasez, adaptado de RANDOMIZED_CONSTRUCT; cada fila descubierta pesa d_i**(-beta)
    ! y se elige la variable con mayor cociente entre cobertura ponderada y coste c_j; después se eliminan las redundantes
    ! Aquí cada individuo tiene su propio beta.

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:), r_index(:), c_index(:)
    INTEGER, INTENT(IN) :: n_CSR, m_CSC
	
    DOUBLE PRECISION, INTENT(IN) :: c(:)
    DOUBLE PRECISION, INTENT(IN) :: beta
	
    INTEGER, INTENT(IN) :: k_rcl
	
    LOGICAL, INTENT(INOUT) :: x(:)
	
    DOUBLE PRECISION, INTENT(OUT) :: z

    INTEGER :: i, j, k, s, t, covered, j_chosen, n_chosen, n_cand, n_rcl
	
    INTEGER, ALLOCATABLE :: cand(:)

    ! cnt(j) cuenta las filas descubiertas que cubre j; con un beta grande los pesos son casi cero, así que el contador indica si j aún
    ! cubre alguna fila descubierta

    INTEGER, ALLOCATABLE :: cnt(:)
	
    LOGICAL, ALLOCATABLE :: covered_row(:)
	
    INTEGER, ALLOCATABLE :: v_chosen(:), best_j(:)
	
    DOUBLE PRECISION, ALLOCATABLE :: row_w(:) ! Peso d_i**(-beta); pasa a cero cuando se cubre la fila
    DOUBLE PRECISION, ALLOCATABLE :: num(:) ! Suma de los pesos de las filas descubiertas que cubre cada variable
    DOUBLE PRECISION, ALLOCATABLE :: best_r(:)
	
    LOGICAL, ALLOCATABLE :: in_cand(:)
	
    DOUBLE PRECISION :: nota_j, u


    ALLOCATE(row_w(n_CSR))
    ALLOCATE(num(m_CSC))
    ALLOCATE(in_cand(m_CSC))
    ALLOCATE(cand(m_CSC))
    ALLOCATE(cnt(m_CSC))
    ALLOCATE(covered_row(n_CSR))
    ALLOCATE(best_j(k_rcl))
    ALLOCATE(best_r(k_rcl))

    DO i = 1, n_CSR
        row_w(i) = DBLE(r_index(i+1) - r_index(i))**(-beta)
		
    ENDDO

    covered     = 0
    covered_row = .FALSE.

    ! Filas que ya cubre x

    DO j = 1, m_CSC
        IF (x(j)) THEN
            DO t = c_index(j), c_index(j + 1) - 1
                IF (.NOT. covered_row(CSC(t))) THEN
                    covered_row(CSC(t)) = .TRUE.
					
                    row_w(CSC(t)) = 0.0D0
                    covered       = covered + 1
					
                ENDIF
				
            ENDDO
			
        ENDIF
		
    ENDDO

    ! Puntuaciones y candidatas calculadas solo a partir de las filas descubiertas

    num     = 0.0D0
    cnt     = 0
    in_cand = .FALSE.
    n_cand  = 0

    DO i = 1, n_CSR
        IF (.NOT. covered_row(i)) THEN
            DO s = r_index(i), r_index(i + 1) - 1
                j      = CSR(s)
                num(j) = num(j) + row_w(i)
                cnt(j) = cnt(j) + 1
				
                IF (.NOT. in_cand(j)) THEN
                    in_cand(j)   = .TRUE.
                    n_cand       = n_cand + 1
                    cand(n_cand) = j
					
                ENDIF
				
            ENDDO
			
        ENDIF
		
    ENDDO

    DO WHILE (covered < n_CSR)

        ! Se conservan las k_rcl variables con mayor cociente num_j / c_j

        best_j = 0
        best_r = -1.0D0

        DO k = 1, n_cand

            j = cand(k)

            IF (x(j) .OR. cnt(j) == 0) CYCLE

            nota_j = num(j) / c(j)

            IF (nota_j > best_r(k_rcl)) THEN

                t = k_rcl

                DO WHILE (t > 1) ! Se desplazan una posición hacia abajo las candidatas con peor puntuación
                    IF (best_r(t - 1) >= nota_j) EXIT
					
                    best_r(t) = best_r(t - 1)
                    best_j(t) = best_j(t - 1)
					
                    t = t - 1
					
                ENDDO

                best_r(t) = nota_j
                best_j(t) = j

            ENDIF

        ENDDO

        n_rcl = COUNT(best_j > 0)

        IF (n_rcl == 1) THEN
            j_chosen = best_j(1)
			
        ELSE
            CALL RANDOM_NUMBER(u)
			
            j_chosen = best_j(1 + INT(u * n_rcl)) ! Una de las n_rcl mejores candidatas, todas con la misma probabilidad
			
        ENDIF

        x(j_chosen) = .TRUE.

        DO t = c_index(j_chosen), c_index(j_chosen + 1) - 1

            i = CSC(t)

            IF (.NOT. covered_row(i)) THEN ! Se resta el peso de la fila a cada variable que la cubre

                DO s = r_index(i), r_index(i + 1) - 1
                    num(CSR(s)) = num(CSR(s)) - row_w(i)
                    cnt(CSR(s)) = cnt(CSR(s)) - 1
					
                ENDDO

                covered_row(i) = .TRUE.
                row_w(i)       = 0.0D0
                covered        = covered + 1

            ENDIF

        ENDDO

    ENDDO

    ! Se eliminan las variables redundantes con DEL_RED, que trabaja con una lista

    n_chosen = COUNT(x)
	
    ALLOCATE(v_chosen(n_chosen))

    k = 0
    z = 0.0D0

    DO j = 1, m_CSC
        IF (x(j)) THEN
            k = k + 1
			
            v_chosen(k) = j
			
            z = z + c(j)
			
        ENDIF
		
    ENDDO

    CALL DEL_RED(CSC, c_index, n_CSR, c, v_chosen, n_chosen, z)

    x = .FALSE.

    DO k = 1, n_chosen
        x(v_chosen(k)) = .TRUE.
		
    ENDDO

    DEALLOCATE(row_w)
    DEALLOCATE(num)
    DEALLOCATE(in_cand)
    DEALLOCATE(cand)
    DEALLOCATE(cnt)
    DEALLOCATE(covered_row)
    DEALLOCATE(best_j)
    DEALLOCATE(best_r)
    DEALLOCATE(v_chosen)

  ENDSUBROUTINE REPAIR_SCARCITY


  SUBROUTINE GENETIC_BETA_GAMMA(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, n_pop, n_gen, p_mut, k_rcl, sigma_min, &
                          x_best, z_best, beta_best, beta_mean, z_ini, time, t_max, n_done, x_start, beta_start)

    ! Algoritmo genético en el que cada individuo tiene su propio beta para el criterio de escasez; en cada generación,
    ! los individuos compiten uno contra uno y los ganadores se emparejan al azar, por lo que el mejor siempre sobrevive
    ! Los descendientes sustituyen a los perdedores y se reparan con su propio beta, que sigue una distribución Gamma
    ! cuya media es el promedio de los betas de sus progenitores ponderado por 1/z, de modo que nunca es negativo

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: CSR(:), CSC(:), r_index(:), c_index(:)
    INTEGER, INTENT(IN) :: n_CSR, m_CSC
	
    DOUBLE PRECISION, INTENT(IN) :: c(:)
	
    INTEGER, INTENT(IN) :: n_pop ! Debe ser múltiplo de 4
    INTEGER, INTENT(IN) :: n_gen
	
    DOUBLE PRECISION, INTENT(IN) :: p_mut
	
    INTEGER, INTENT(IN) :: k_rcl
	
    DOUBLE PRECISION, INTENT(IN) :: sigma_min ! Desviación típica mínima del beta de un descendiente
	
    LOGICAL, ALLOCATABLE, INTENT(OUT) :: x_best(:)
	
    DOUBLE PRECISION, INTENT(OUT) :: z_best, beta_best
    DOUBLE PRECISION, INTENT(OUT) :: beta_mean
    DOUBLE PRECISION, INTENT(OUT) :: z_ini, time
    DOUBLE PRECISION, INTENT(IN) :: t_max ! Límite de tiempo en segundos
	
    INTEGER, INTENT(OUT) :: n_done ! Número de generaciones completadas
    LOGICAL, INTENT(IN), OPTIONAL :: x_start(:) ! Solución para el individuo 1 (Scarcity+R)
	
    DOUBLE PRECISION, INTENT(IN), OPTIONAL :: beta_start ! Su beta; normalmente 0,5 dio el mejor resultado

    INTEGER :: i, j, k, p, gen, g, w1, w2, l1, l2
	
    DOUBLE PRECISION :: t_inicio, t_fin
	
    INTEGER, ALLOCATABLE :: perm(:)
	
    LOGICAL, ALLOCATABLE :: pop(:,:) ! pop(j, p) = .TRUE. si el individuo p contiene la variable j
	
    DOUBLE PRECISION, ALLOCATABLE :: z(:)
    DOUBLE PRECISION, ALLOCATABLE :: beta(:) ! Beta de cada individuo
    DOUBLE PRECISION, ALLOCATABLE :: u_vec(:)
	
    DOUBLE PRECISION :: u, mu, sigma
	
    INTEGER :: k_gam ! Parámetro de forma de Gamma, entero para gamdev
	
    INTEGER, ALLOCATABLE :: win(:), los(:)


    IF (MOD(n_pop, 4) /= 0) THEN
        WRITE(*,*) 'The size of the population has to be a multiple of 4.'
        STOP
		
    ENDIF

    CALL CPU_TIME(t_inicio)

    ALLOCATE(perm(n_pop))
    ALLOCATE(pop(m_CSC, n_pop))
    ALLOCATE(z(n_pop))
    ALLOCATE(beta(n_pop))
    ALLOCATE(u_vec(m_CSC))
    ALLOCATE(x_best(m_CSC))
    ALLOCATE(win(n_pop/2))
    ALLOCATE(los(n_pop/2))

    ! Población inicial con un beta aleatorio en [0, 1] para cada individuo

    DO p = 1, n_pop
        CALL RANDOM_NUMBER(beta(p))
		
        pop(:, p) = .FALSE.
		
        CALL REPAIR_SCARCITY(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, beta(p), k_rcl, pop(:, p), z(p))
		
    ENDDO

    IF (PRESENT(x_start)) THEN
        pop(:, 1) = x_start
        z(1)      = SUM(c, MASK=x_start)
        beta(1)   = 0.5D0
		
        IF (PRESENT(beta_start)) beta(1) = beta_start
		
    ENDIF

    ! Mejor solución x*

    p = MINLOC(z, 1)
	
    z_best    = z(p)
    x_best    = pop(:, p)
    beta_best = beta(p)
    z_ini     = z_best

    DO p = 1, n_pop
        perm(p) = p
		
    ENDDO

    DO gen = 1, n_gen

        CALL CPU_TIME(t_fin)
		
        IF (t_fin - t_inicio >= t_max) EXIT ! Se detiene al agotar el tiempo

        ! Se mezcla la población con el algoritmo de Fisher-Yates

        DO k = n_pop, 2, -1
            CALL RANDOM_NUMBER(u)
			
            i       = 1 + INT(u * k)
            p       = perm(k)
            perm(k) = perm(i)
            perm(i) = p
			
        ENDDO

        ! Duelos uno contra uno; sobrevive el individuo de menor coste

        DO g = 1, n_pop / 2
            IF (z(perm(2*g-1)) <= z(perm(2*g))) THEN
                win(g) = perm(2*g-1)
                los(g) = perm(2*g)
				
            ELSE
                win(g) = perm(2*g)
                los(g) = perm(2*g-1)
				
            ENDIF
			
        ENDDO

        ! Se emparejan los ganadores al azar

        DO k = n_pop / 2, 2, -1
            CALL RANDOM_NUMBER(u)
			
            i      = 1 + INT(u * k)
            p      = win(k)
            win(k) = win(i)
            win(i) = p
			
        ENDDO

        DO g = 1, n_pop / 4

            w1 = win(2*g-1)
            w2 = win(2*g)
            l1 = los(2*g-1)
            l2 = los(2*g)

            ! Cruce uniforme

            CALL RANDOM_NUMBER(u_vec)

            DO j = 1, m_CSC
                IF (u_vec(j) < 0.5D0) THEN
                    pop(j, l1) = pop(j, w1)
                    pop(j, l2) = pop(j, w2)
					
                ELSE
                    pop(j, l1) = pop(j, w2)
                    pop(j, l2) = pop(j, w1)
					
                ENDIF
				
            ENDDO

            ! Beta de los descendientes; gamdev solo admite un parámetro de forma entero k, así que se redondea y se usa la escala mu / k
            ! para conservar la media; se utiliza la implementación de la distribución Gamma de Ángel Felipe

            mu    = (beta(w1) / z(w1) + beta(w2) / z(w2)) / (1.0D0 / z(w1) + 1.0D0 / z(w2)) ! Media
            sigma = MAX(sigma_min, 0.5D0 * ABS(beta(w1) - beta(w2))) ! Desviación típica

            IF (mu > 0.0D0) THEN
                k_gam    = MAX(1, NINT((mu / sigma)**2))
                beta(l1) = (mu / DBLE(k_gam)) * DBLE(gamdev(k_gam))
                beta(l2) = (mu / DBLE(k_gam)) * DBLE(gamdev(k_gam))
				
            ELSE ! Si ambos progenitores tienen beta = 0 (G2var), sus descendientes también
                beta(l1) = 0.0D0
                beta(l2) = 0.0D0
				
            ENDIF

            ! Mutación de cada bit con probabilidad p_mut

            CALL RANDOM_NUMBER(u_vec)
			
            WHERE (u_vec < p_mut) pop(:, l1) = .NOT. pop(:, l1)

            CALL RANDOM_NUMBER(u_vec)
			
            WHERE (u_vec < p_mut) pop(:, l2) = .NOT. pop(:, l2)

            ! Reparación con el beta de cada descendiente

            CALL REPAIR_SCARCITY(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, beta(l1), 1, pop(:, l1), z(l1))
            CALL REPAIR_SCARCITY(CSR, r_index, CSC, c_index, n_CSR, m_CSC, c, beta(l2), 1, pop(:, l2), z(l2))

            ! Se actualiza x*

            IF (z(l1) < z_best) THEN
                z_best    = z(l1)
                x_best    = pop(:, l1)
                beta_best = beta(l1)
				
            ENDIF

            IF (z(l2) < z_best) THEN
                z_best    = z(l2)
                x_best    = pop(:, l2)
                beta_best = beta(l2)
				
            ENDIF

        ENDDO

    ENDDO

    n_done    = gen - 1
    beta_mean = SUM(beta) / DBLE(n_pop)

    CALL CPU_TIME(t_fin)
	
    time = t_fin - t_inicio

    DEALLOCATE(perm)
    DEALLOCATE(pop)
    DEALLOCATE(z)
    DEALLOCATE(beta)
    DEALLOCATE(u_vec)
    DEALLOCATE(win)
    DEALLOCATE(los)

  ENDSUBROUTINE GENETIC_BETA_GAMMA

ENDMODULE


!!! PROGRAMA PRINCIPAL

PROGRAM PH
  USE SET_COVERING
  USE ran_state, ONLY: ran_seed ! Semilla de gamdev para GENETIC_BETA_GAMMA

  IMPLICIT NONE

  CHARACTER(512), PARAMETER :: data_file = 'SCP19.dat', sol_file = 'PM19.sol'
  CHARACTER(512), PARAMETER :: summary_file = 'PM_resumen.csv', trace_prefix = 'PM'

  REAL(double_precision) :: z_ref, lagr_bound, lagr_start
  
  INTEGER :: lagr_iterations
  
  INTEGER, ALLOCATABLE :: lagr_coverage(:)
  LOGICAL, ALLOCATABLE :: X_lagr(:)

  INTEGER, PARAMETER :: seed = 19019, repetitions = 1

  ! HLagr debe ser siempre el ultimo metodo (se calcula aparte como referencia)

  CHARACTER(20), PARAMETER :: methods(10) = [CHARACTER(20) :: &
    'Scarcity+R', 'Scarcity+R+LS', 'TabuSearch', &
    'ReactiveGRASP', 'GeneticBetaGamma', 'GVNS', &
    'G2r+R', 'OGrow2R', 'G2v+R', 'HLagr']

  LOGICAL, PARAMETER :: show_in_sol(10) = &
    [.TRUE., .TRUE., .TRUE., .TRUE., .TRUE., .TRUE., .FALSE., .FALSE., .FALSE., .TRUE.]

  ! Parametros del genetico Beta-Gamma (los de constructivo.f90)

  INTEGER, PARAMETER :: ga_pop = 80, ga_k_rcl = 3, ga_gen = 1000000
  
  REAL(double_precision), PARAMETER :: ga_p_mut = 0.001_double_precision, ga_sigma_min = 0.05_double_precision
  REAL(double_precision), PARAMETER :: ga_beta_start = 0.5_double_precision

  INTEGER :: n_chosen, n_done, n_rseed
  INTEGER, ALLOCATABLE :: v_chosen(:), rseed(:)

  LOGICAL, ALLOCATABLE :: x_best(:), x_start(:)

  REAL(double_precision) :: opt, run_time, z_best, z_ini, beta_best, beta_mean, ga_t_max

  INTEGER :: sol_unit, summary_unit, method_id, repetition, arg_status
  INTEGER :: method_counts(SIZE(methods))

  INTEGER(INT64) :: run_seed

  LOGICAL, ALLOCATABLE :: X(:)

  REAL(double_precision) :: end_cpu, cinf, gap
  REAL(double_precision) :: method_costs(SIZE(methods)), method_times(SIZE(methods))

  CHARACTER(512) :: trace_file
  CHARACTER(32) :: repetition_label
  CHARACTER(128) :: cpu_arg


  ! Definicion de criterio de parada

  IF (COMMAND_ARGUMENT_COUNT() == 1) THEN
    CALL GET_COMMAND_ARGUMENT(1, cpu_arg, STATUS = arg_status)

    cpu_arg = ADJUSTL(cpu_arg)

    READ(cpu_arg, *, IOSTAT = arg_status) max_cpu_seconds

  ENDIF

  ! Llamada a los datos 

  CALL READ_DATA(TRIM(data_file))
  ALLOCATE(X(ncols), best_solution(ncols))

  cinf = DUAL_BOUND()

  ! Calcula una sola vez la referencia factible mediante la heuristica lagrangiana
  
  ALLOCATE(X_lagr(ncols), lagr_coverage(nrows))
  
  CALL CPU_TIME(lagr_start)
  
  CALL LAGRANGIAN_HEURISTIC(X_lagr, lagr_bound, lagr_iterations)
  
  CALL CPU_TIME(end_cpu)
  
  method_times(SIZE(methods)) = end_cpu - lagr_start
  
  CALL COMPUTE_COVERAGE(X_lagr, lagr_coverage)
  
  z_ref = COST(X_lagr)
  
  method_costs(SIZE(methods))  = z_ref
  method_counts(SIZE(methods)) = COUNT(X_lagr)

  ! Registro de los resultados

  OPEN(NEWUNIT = sol_unit, FILE = TRIM(sol_file), STATUS = 'replace', ACTION = 'write')
  OPEN(NEWUNIT = summary_unit, FILE = TRIM(summary_file), STATUS = 'replace', ACTION = 'write')

  WRITE(summary_unit, '(A)') 'method,repetition,seed,z,cpu_s,num_var,evaluations,gap_pct'

  WRITE(sol_unit, '(A)') REPEAT('=', 204)
  WRITE(sol_unit, '(A)') &
    ' PRACTICA METAHEURISTICAS: EL PROBLEMA DEL CUBRIMIENTO - ' // &
    'DANIEL RODRIGUEZ CALDERON Y JAVIER CABRERA TORRES '
  WRITE(sol_unit, '(A)') REPEAT('=', 204)

  WRITE(sol_unit, '(/, A)') REPEAT('-', 204)
  WRITE(sol_unit, '(A)') ' DATOS DE ENTRADA Y PARAMETROS DE EJECUCION'
  WRITE(sol_unit, '(A)') ' Datos:   ' // TRIM(data_file)
  WRITE(sol_unit, '(A)') REPEAT('-', 204)

  WRITE(sol_unit, '(/, A, I18)')   ' m                 = ', nrows
  WRITE(sol_unit, '(A, I18)')      ' n                 = ', ncols
  WRITE(sol_unit, '(A, I18)')      ' nnz               = ', nnz

  WRITE(sol_unit, '(/, A, I18)')   ' Semilla           = ', seed
  WRITE(sol_unit, '(A, I18)')      ' Repeticiones      = ', repetitions

  IF (max_cpu_seconds > 0.0_double_precision) THEN
    WRITE(sol_unit, '(A, F18.8)') ' Max_CPU           = ', max_cpu_seconds

  ELSE
    WRITE(sol_unit, '(A, I18)')     ' Max_eval          = ', max_evaluations

  ENDIF

  WRITE(sol_unit, '(/, A, F18.8)') ' Beta_escasez      = ', scarcity_beta
  WRITE(sol_unit, '(A, F18.8)')    ' Alfa_RCL          = ', rcl_alpha

  WRITE(sol_unit, '(/, A, I18)')   ' Cand_local        = ', local_candidates
  WRITE(sol_unit, '(A, I18)')      ' Barridos_local    = ', local_sweeps


  WRITE(sol_unit, '(/, A, I18)')   ' Tenencia_tabu     = ', tabu_tenure
  WRITE(sol_unit, '(A, I18)')      ' Cand_tabu         = ', tabu_candidates
  WRITE(sol_unit, '(A, F18.8)')    ' Peso_frec         = ', frequency_weight


  WRITE(sol_unit, '(/, A, I18)')   ' K_max             = ', k_max

  WRITE(sol_unit, '(/, A, I18)')   ' Tam_pob_GA        = ', ga_pop
  WRITE(sol_unit, '(A, I18)')      ' K_rcl_GA          = ', ga_k_rcl
  WRITE(sol_unit, '(A, F18.8)')    ' Prob_mut_GA       = ', ga_p_mut
  WRITE(sol_unit, '(A, F18.8)')    ' Sigma_min_GBG     = ', ga_sigma_min

  WRITE(sol_unit, '(/, A, F18.8)') ' Ref_HLagr         = ', z_ref
  WRITE(sol_unit, '(A,F18.8)')     ' Cinf_HLagr        = ', lagr_bound
  
  WRITE(sol_unit, '(/A, F18.8)')   ' Cinf_dual         = ', cinf

  DO repetition = 1, repetitions
    WRITE(sol_unit, '(/,A,I18)')   ' Repeticion        = ', repetition
    WRITE(repetition_label, '(I0)') repetition

    run_seed = 1_INT64 + MODULO(INT(seed, INT64) + INT(repetition, INT64) - 2_INT64, 2147483646_INT64)

    DO method_id = 1, SIZE(methods) - 1
      X             = .FALSE.
      best_solution = .FALSE.
      best_cost     = HUGE(1.0_double_precision)
      evaluations   = 0
      random_state  = run_seed
      trace_file    = TRIM(trace_prefix) // '_' // TRIM(methods(method_id)) // '_r' // TRIM(repetition_label) // '.csv'

      OPEN(NEWUNIT = trace_unit, FILE = TRIM(trace_file), STATUS = 'replace', ACTION = 'write')

      WRITE(trace_unit, '(A)') 'evaluations,cpu_s,z_candidate,z_best_feasible'

      CALL CPU_TIME(start_time)

      ! 0. Punto inicial comun, sin heredar resultados de otro metodo

      IF ((method_id <= 4 .OR. method_id == 6)) THEN
        CALL RANDOMIZED_CONSTRUCT(X, 0.0_double_precision)
        CALL REMOVE_REDUNDANT(X)
        CALL RECORD_SOLUTION(X)

      ENDIF

      ! Semillas de RANDOM_NUMBER y gamdev 

      CALL RANDOM_SEED(SIZE = n_rseed)
	  
      IF (.NOT. ALLOCATED(rseed)) ALLOCATE(rseed(n_rseed))
	  
      rseed = INT(run_seed)
	  
      CALL RANDOM_SEED(PUT = rseed)
	  
      CALL ran_seed(sequence = INT(run_seed))

      ! Limite de tiempo de los geneticos 

      ga_t_max = max_cpu_seconds
	  
      IF (ga_t_max <= 0.0_double_precision) ga_t_max = 60.0_double_precision

      n_done = -1

      SELECT CASE (method_id)

      ! 1. Constructivo por escasez con eliminacion de redundantes

      CASE (1)
	  
        ! La solucion se ha construido al inicializar el metodo.

      ! 2. Constructivo anterior seguido de busqueda local

      CASE (2)
        CALL LOCAL_SEARCH(X)

      ! 3. Busqueda Tabu

      CASE (3)
        CALL TABU_SEARCH(X)

      ! 4. GRASP reactivo

      CASE (4)
        CALL GRASP(X)

      ! 5. Genetico con beta individual Gamma, con Scarcity+R como individuo 1

      CASE (5)
        IF (ALLOCATED(x_start)) DEALLOCATE(x_start)
		
        ALLOCATE(x_start(ncols))

        x_start = .FALSE.

        CALL RANDOMIZED_CONSTRUCT(x_start, 0.0_double_precision)
		
        CALL REMOVE_REDUNDANT(x_start)

        CALL GENETIC_BETA_GAMMA(row_col_idx, row_ptr, col_row_idx, col_ptr, nrows, ncols, C, ga_pop, ga_gen, ga_p_mut, &
                                ga_k_rcl, ga_sigma_min, x_best, z_best, beta_best, beta_mean, z_ini, run_time, ga_t_max, &
                                n_done, x_start, ga_beta_start)

        X = x_best

      ! 6. Busqueda en Entorno Variable General

      CASE (6)
        CALL VARIABLE_NEIGHBORHOOD_SEARCH(X)

      ! 7. Voraz por filas ordenadas con eliminacion de redundantes 

      CASE (7)
        CALL Grow2R(row_col_idx, row_ptr, col_row_idx, col_ptr, nrows, ncols, C, v_chosen, n_chosen, opt, run_time)

        X                      = .FALSE.
        X(v_chosen(1:n_chosen)) = .TRUE.

      ! 8. Voraz por filas con orden previo de filas 

      CASE (8)
        CALL OGrow2R(row_col_idx, row_ptr, col_row_idx, col_ptr, nrows, ncols, C, v_chosen, n_chosen, opt, run_time)

        X                      = .FALSE.
        X(v_chosen(1:n_chosen)) = .TRUE.

      ! 9. Voraz G2var con eliminacion de redundantes 

      CASE (9)
        CALL G2varR(row_col_idx, row_ptr, col_row_idx, col_ptr, nrows, ncols, C, v_chosen, n_chosen, opt, run_time)

        X                      = .FALSE.
        X(v_chosen(1:n_chosen)) = .TRUE.

      END SELECT

      ! Los metodos 1-4 y GVNS registran su mejor solucion en best_solution

      IF ((method_id <= 4 .OR. method_id == 6)) X = best_solution

      CALL CPU_TIME(end_cpu)

      CLOSE(trace_unit)

      IF (show_in_sol(method_id)) THEN
        CALL WRITE_SOL(sol_unit, TRIM(methods(method_id)), X, end_cpu - start_time)

        WRITE(sol_unit, '(/A,I18)') ' Evaluaciones      = ', evaluations
        WRITE(sol_unit, '(A,I18)') ' Semilla           = ', run_seed

        IF (n_done >= 0) THEN
          WRITE(sol_unit, '(/A,I18)')   ' Generaciones      = ', n_done
          WRITE(sol_unit, '(A,F18.8)') ' z_ini (pob. ini.) = ', z_ini

        ENDIF

        IF (method_id == 5) THEN
          WRITE(sol_unit, '(A,F18.8)') ' Beta_mejor        = ', beta_best
          WRITE(sol_unit, '(A,F18.8)') ' Beta_media        = ', beta_mean

        ENDIF

      ENDIF

      method_costs(method_id)  = COST(X)
      method_counts(method_id) = COUNT(X)
      method_times(method_id)  = end_cpu - start_time
      gap                      = -1.0_double_precision

      IF (z_ref > 0.0_double_precision) gap = 100.0_double_precision * (COST(X) - z_ref) / z_ref

      WRITE(summary_unit, '(A,A,I0,A,I0,A,ES23.15,A,ES23.15,A,I0,A,I0,A,ES23.15)') &
        TRIM(methods(method_id)), ',', repetition, ',', run_seed, ',', COST(X), ',', &
        method_times(method_id), ',', COUNT(X), ',', evaluations, ',', gap

    ENDDO

    CALL WRITE_SOL(sol_unit, 'HLagr', X_lagr, method_times(SIZE(methods)))
	
    WRITE(sol_unit, '(/A,I18)') ' Iter_lagr         = ', lagr_iterations
    WRITE(summary_unit, '(A,I0,A,ES23.15,A,ES23.15,A,I0,A)') &
      'HLagr,', repetition, ',,', z_ref, ',', method_times(SIZE(methods)), ',', COUNT(X_lagr), ',,0'

    CALL WRITE_TABLES(sol_unit, TRIM(data_file), PACK(methods, show_in_sol), &
                      PACK(method_costs, show_in_sol), PACK(method_counts, show_in_sol), &
                      PACK(method_times, show_in_sol), cinf, z_ref)

  ENDDO

  CLOSE(sol_unit)
  CLOSE(summary_unit)

  ! Comprobacion de ejecucion al estilo de Programacion Cientifica

  WRITE(*, '(A)') 'TODO OK'

ENDPROGRAM
