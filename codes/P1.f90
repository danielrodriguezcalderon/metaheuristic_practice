!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!!!
!!!    PRACTICA   1: ALGORITMOS HEURISTICOS PARA EL SET COVERING PROBLEM
!!!                  ===================================================
!!!
!!!                 =====              ===============================================
!!!    Nº de orden: | 19|  Estudiante: | RODRIGUEZ CALDERON, DANIEL                  |
!!!                 =====              ===============================================
!!!
!!!    Dada la matriz A(m,n) y el vector de costes c(n) sea el problema de cubrimiento
!!!    min {z = c'x | Ax >= 1, x binaria} cuyos datos estan en el fichero SCP19.dat.
!!!
!!!    La estructura de los datos de este fichero es:
!!!    - primera linea: numero de filas (m), numero de variables (n)
!!!    - siguientes lineas: costes c(j) de las variables
!!!    - siguientes lineas: para cada fila i (i=1..m) se incluye a continuacion
!!!      - una linea con el numero de variables que la cubren
!!!      - en las siguientes lineas los indices de las variables que la cubren
!!!
!!!    Ejemplo. - Sea el problema con datos: m=3, n=5, c = (2,5,4,3,1)
!!!              A(1,:) = (1,0,0,1,0), A(2,:) = (0,1,0,1,1), A(3,:) = (0,1,1,0,0)
!!!
!!!    El fichero que contendria sus datos tendria el siguiente contenido:
!!!
!!!    3 5
!!!    2 5 4 3 1
!!!    2
!!!    1 4
!!!    3
!!!    2 4 5
!!!    2
!!!    2 3
!!!
!!!    Aplicar algoritmos heuristicos a este problema. Para la eliminacion de
!!!    variables redundantes considerarlas en el orden de mayor a menor coste.
!!!
!!!    Para cada algoritmo implementado indicar los resultados siguientes:
!!!
!!!    - Nombre del algoritmo.
!!!    - Solucion obtenida x (poner solo los indices de las variables con valor 1)
!!!    - Valor de la funcion objetivo z(x)
!!!    - Tiempo CPU utilizado por el algoritmo
!!!
!!!    Algunos algoritmos heuristicos:
!!!      G1var : Greedy * variables: mayor numero de filas no cubiertas
!!!      G1v+R : G1var + eliminacion de columnas redundantes
!!!      G2var : Greedy * variables: mayor ratio nummero de filas no cubiertas/coste
!!!      G2v+R : G2var + eliminacion de columnas redundantes
!!!      G1row : Greedy * filas: menor coste
!!!      G1r+R : G1row + eliminacion de columnas redundantes
!!!      G2row : Greedy * filas: menor ratio coste/numero de filas no cubiertas
!!!      G2r+R : G2row + eliminacion de columnas redundantes
!!!
!!!
!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!!!
!!!    NOTA: Se elige una redaccion basada en la notacion de los pdfs del curso de TAO
!!!          con ligeras alteraciones de la misma para claridad en la lectura del algoritmo
!!!
!!!          Ademas, se opta por una redaccion del codigo en ingles, con comentarios en español
!!!
!!!  @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@



!!! MODULO DE DATOS Y SUBRUTINAS/FUNCIONES PARA LECTURA, RESOLUCION Y ESCRITURA DEL SET COVERING PROBLEM

MODULE SET_COVERING
  USE ISO_FORTRAN_ENV, ONLY: REAL64, INT64

  IMPLICIT NONE
  
  INTEGER, PARAMETER :: double_precision = REAL64
  INTEGER :: nrows, ncols, nnz
  INTEGER, ALLOCATABLE :: cost_order(:)
  INTEGER, ALLOCATABLE :: row_ptr(:), row_col_idx(:)
  INTEGER, ALLOCATABLE :: col_ptr(:), col_row_idx(:)

  REAL(double_precision), ALLOCATABLE :: c(:)

CONTAINS


  ! SUBROUTINE PARA LECTURA DE DATOS DISPEROS
  ! (Lectura dispersa: CSR -Compressed Sparse Row-, y CSC -Compressed Sparse Column-)
  !
  ! - Lee del archivo "data_file" las dimensiones, costes y columnas de cada fila
  !
  ! - Primera pasada: 
  !    - Lee el numero de columnas que cubren cada fila
  !      y obtiene el total de elementos no nulos
  !
  ! - Segunda pasada: 
  !    - Construye la estructura por filas (row_ptr, row_col_idx)
  !
  !    - Construye la estructura por columnas (col_ptr, col_row_idx)
  !
  !    - Ordena los indices de las columnas por coste decreciente en cost_order,
  !      para utilizarlos posteriormente en la eliminacion de redundantes

  SUBROUTINE READ_DATA(data_file)
    CHARACTER(*), INTENT(IN) :: data_file

    INTEGER :: data_unit, i, j, k, idx_nnz, ptr_end, ptr_begin, nind, M_read, N_read
    INTEGER(INT64) :: nnz_total
    INTEGER, ALLOCATABLE :: idx_temp(:), ncolj(:)


    OPEN(NEWUNIT = data_unit, FILE = TRIM(data_file), STATUS = 'old', AcTION = 'read')

    READ(data_unit, *) nrows, ncols

    ALLOCATE(c(ncols), cost_order(ncols), row_ptr(nrows + 1), col_ptr(ncols + 1))
    ALLOCATE(idx_temp(ncols), ncolj(ncols))

    ncolj = 0

    READ(data_unit, *) c

    nnz_total = 0_INT64

    DO i = 1, nrows
      READ(data_unit, *) k

      row_ptr(i)  = k
      nnz_total   = nnz_total + INT(k, INT64)

      READ(data_unit, *) idx_temp(1:k)

    ENDDO

    nnz = INT(nnz_total)

    ALLOCATE(row_col_idx(nnz), col_row_idx(nnz))

    REWIND(data_unit)

    READ(data_unit, *) M_read, N_read
    READ(data_unit, *) c

    ptr_begin = 1

    DO i = 1, nrows
      nind       = row_ptr(i)
      row_ptr(i) = ptr_begin

      READ(data_unit, *) k
      READ(data_unit, *) row_col_idx(ptr_begin:ptr_begin + nind - 1)

      DO idx_nnz = ptr_begin, ptr_begin + nind - 1
        j        =  row_col_idx(idx_nnz)
        ncolj(j) =  ncolj(j) + 1

      ENDDO

      ptr_begin = ptr_begin + nind

    ENDDO

    row_ptr(nrows + 1) = ptr_begin

    CLOSE(data_unit)

    ptr_begin = 1

    DO j = 1, ncols
      col_ptr(j) =  ptr_begin
      ptr_begin  =  ptr_begin + ncolj(j)

    ENDDO

    col_ptr(ncols + 1) = ptr_begin
    ncolj              = 0

    DO i = 1, nrows
      DO idx_nnz = row_ptr(i), row_ptr(i + 1) - 1
        j                                  = row_col_idx(idx_nnz)
        col_row_idx(col_ptr(j) + ncolj(j)) = i
        ncolj(j)                           = ncolj(j) + 1

      ENDDO

    ENDDO

    DEALLOCATE(idx_temp, ncolj)

    cost_order = [(j, j = 1, ncols)]

    DO i = 2, ncols
      k       = cost_order(i)
      ptr_end = i - 1

      DO WHILE (ptr_end >= 1)
        IF (c(cost_order(ptr_end)) >= c(k)) EXIT

        cost_order(ptr_end + 1) = cost_order(ptr_end)
        ptr_end                 = ptr_end - 1

      ENDDO

      cost_order(ptr_end + 1) = k

    ENDDO

  ENDSUBROUTINE


  ! FUNCION DE COSTE DE SOLUCION x
  ! 
  ! - Devuelve la suma de costes: z(x)

  REAL(double_precision) FUNCTION COST(x)
    LOGICAL, INTENT(IN) :: x(:)


    COST = SUM(c, MASK = x)

  END FUNCTION


  ! SUBROUTINE PARA CALCULO DE COBERTURA DE FILAS POR COLUMNA
  !
  ! - Recorre las columnas seleccionadas mediante la estructura dispersa por columnas
  !
  ! - Devuelve en ncol(i) cuantas columnas seleccionadas cubren la fila i
  !
  ! - Si ncol(i) = 0 identifica una fila descubierta
  !
  ! - Si ncol(i) = 1 identifica una fila cubierta por una unica columna

  SUBROUTINE COMPUTE_COVERAGE(x, ncol)
    LOGICAL, INTENT(IN) :: x(:)
    INTEGER, INTENT(OUT) :: ncol(:)
    INTEGER :: i, j, idx_nnz


    ncol = 0

    DO j = 1, ncols
      IF (.NOT. x(j)) CYCLE

      DO idx_nnz = col_ptr(j), col_ptr(j + 1) - 1
        i       = col_row_idx(idx_nnz)
        ncol(i) = ncol(i) + 1

      ENDDO

    ENDDO

  ENDSUBROUTINE


  ! SUBROUTINE PARA ELIMINACION DE COLUMNAS REDUNDANTES
  !
  ! - Parte de una solucion factible x y calcula la cobertura de sus filas
  ! 
  ! - Recorre las columnas seleccionadas en orden de mayor a menor coste
  ! 
  ! - Elimina una columna si todas las filas que cubre tienen otra cobertura
  ! 
  ! - Actualiza ncol despues de cada eliminacion para mantener la factibilidad
  !
  ! - Devuelve x modificada
    
  SUBROUTINE REMOVE_REDUNDANT(x)
    LOGICAL, INTENT(INOUT) :: x(:)
    INTEGER :: ncol(nrows), k, j, idx_nnz, i
    LOGICAL :: remove


    CALL COMPUTE_COVERAGE(x, ncol)

    DO k = 1, ncols
      j = cost_order(k)

      IF (.NOT. x(j)) CYCLE

      remove = .TRUE.

      DO idx_nnz = col_ptr(j), col_ptr(j + 1) - 1
        i = col_row_idx(idx_nnz)

        IF (ncol(i) <= 1) THEN
          remove = .FALSE.
          EXIT

        ENDIF

      ENDDO

      IF (remove) THEN
        x(j) = .FALSE.

        DO idx_nnz = col_ptr(j), col_ptr(j + 1) - 1
          i       = col_row_idx(idx_nnz)
          ncol(i) = ncol(i) - 1

        ENDDO

      ENDIF

    ENDDO

  ENDSUBROUTINE


  ! SUBROUTINE PARA CONSTRUCCION GREEDY DE SOLUCIONES (Y SOLUCIONES PARCIALES)
  !
  ! - Parte de la seleccion actual x, que puede estar vacia o parcial
  !
  ! - Identifica las filas descubiertas y las columnas todavia disponibles
  !
  ! - Añade columnas segun el modo elegido hasta cubrir todas las filas
  !
  ! - Actualiza la cobertura y recalcula las ganancias
  !
  !
  ! Los modos siguen el orden de primera aparicion de los metodos en el programa principal:
  !
  ! - Modo 1: Metodos 1 (G1var), 2 (G1v+R), 9 (G1var+LS) y 10 (G1v+R+LS)
  !         Seleccion global por maxima cobertura nueva
  !
  ! - Modo 2: Metodos 3 (G2var), 4 (G2v+R), 11 (G2var+LS) y 12 (G2v+R+LS)
  !         Seleccion global por maxima cobertura nueva/coste
  !
  ! - Modo 3: Metodos 5 (G1row), 6 (G1r+R), 13 (G1row+LS) y 14 (G1r+R+LS)
  !         Fila con menos alternativas; columna de menor coste
  !
  ! - Modo 4: Metodos 7 (G2row), 8 (G2r+R), 15 (G2row+LS) y 16 (G2r+R+LS)
  !         Fila con menos alternativas; minimo coste/cobertura nueva
  
  SUBROUTINE GREEDY_CONSTRUCT(mode, x)
    INTEGER, INTENT(IN) :: mode
    LOGICAL, INTENT(INOUT) :: x(:)

    INTEGER :: ncol(nrows), sum_a_M(ncols), u(nrows), i, j, k, p, ptr_begin, idx_nnz
    REAL(double_precision) :: v, vmax, vmin

    LOGICAL :: mask_apj(ncols)
    LOGICAL :: m(nrows), n(ncols)


    CALL COMPUTE_COVERAGE(x, ncol)

    m  = ncol == 0
    n  = .NOT. x

    DO WHILE (ANY(m))

      IF (mode >= 1 .AND. mode <= 4) THEN
        sum_a_M = 0

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          DO idx_nnz = row_ptr(i), row_ptr(i + 1) - 1
            j = row_col_idx(idx_nnz)

            IF (n(j)) sum_a_M(j) = sum_a_M(j) + 1

          ENDDO

        ENDDO

      ENDIF

      IF (mode == 3 .OR. mode == 4) THEN
        u = 0

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          DO idx_nnz = row_ptr(i), row_ptr(i + 1) - 1
            j = row_col_idx(idx_nnz)

            IF (n(j)) u(i) = u(i) + 1

          ENDDO

        ENDDO

      ENDIF

      p = 0

      IF (mode == 3 .OR. mode == 4) THEN

        ! Seleccion de la fila descubierta con menos alternativas
        ! En caso de empate, se conserva la de menor indice

        DO i = 1, nrows
          IF (.NOT. m(i)) CYCLE

          IF (p == 0) THEN

            ! Primera fila descubierta encontrada

            p = i

          ELSE IF (mode == 3 .OR. mode == 4) THEN

            ! Eleccion de fila con menos alternativas
            ! En caso de desempate, se conserva la primera encontrada (menor indice)

            IF (u(i) < u(p)) p = i

          ENDIF

        ENDDO

      ENDIF

      mask_apj = .TRUE.

      IF (p > 0) THEN
        mask_apj = .FALSE.
        mask_apj(row_col_idx(row_ptr(p):row_ptr(p + 1) - 1)) = .TRUE.

      ENDIF

      k    =   0
      vmax = - HUGE(1.0_double_precision)
      vmin =   HUGE(1.0_double_precision)

      DO j = 1, ncols
        IF (.NOT. n(j) .OR. sum_a_M(j) == 0) CYCLE
        IF (.NOT. mask_apj(j)) CYCLE

        SELECT CASE (mode)

        ! Modo 1: Metodos 1 (G1var), 2 (G1v+R), 9 (G1var+LS) y 10 (G1v+R+LS)
        !         Maximizar cobertura nueva

        CASE (1)
          v = REAL(sum_a_M(j), double_precision)

        ! Modo 2: Metodos 3 (G2var), 4 (G2v+R), 11 (G2var+LS) y 12 (G2v+R+LS)
        !         Maximizar cobertura nueva/coste

        CASE (2)
          v = REAL(sum_a_M(j), double_precision) / c(j)

        ! Modo 3: Metodos 5 (G1row), 6 (G1r+R), 13 (G1row+LS) y 14 (G1r+R+LS)
        !         Fila con menos alternativas; minimizar coste

        CASE (3)
          v = c(j)

        ! Modo 4: Metodos 7 (G2row), 8 (G2r+R), 15 (G2row+LS) y 16 (G2r+R+LS)
        !         Fila con menos alternativas; minimizar coste/cobertura nueva

        CASE (4)
          v = c(j) / REAL(sum_a_M(j), double_precision)

        CASE DEFAULT
          ERROR STOP

        END SELECT

        IF (mode == 3 .OR. mode == 4) THEN

          ! Primero se busca el menor valor de v (min)

          IF (v < vmin) THEN
            vmin = v
            k    = j

          ELSE IF (v <= vmin) THEN
            IF (k == 0) THEN

              ! Aun no hay columna elegida

              k = j

            ELSE IF (c(j) < c(k)) THEN

              ! (i) Preferimos la columna de menor coste

              k = j

            ELSE IF (c(j) <= c(k)) THEN

              ! (ii) Hay igualdad de costes, preferimos la columna de menor indice

              IF (j < k) k = j

            ENDIF

          ENDIF

        ELSE

          ! Primero se busca el mayor valor de v (max)

          IF (v > vmax) THEN
            vmax = v
            k    = j

          ELSE IF (v >= vmax) THEN

            IF (k == 0) THEN

              ! Aun no hay columna elegida

              k = j

            ELSE IF (c(j) < c(k)) THEN

              ! (i) Preferimos la columna de menor coste

              k = j

            ELSE IF (c(j) <= c(k)) THEN

              ! (ii) Tambien hay igualdad de costes, preferimos la columna de menor indice

              IF (j < k) k = j

            ENDIF

          ENDIF

        ENDIF

      ENDDO

      IF (k == 0) ERROR STOP

      x(k) = .TRUE.

      DO ptr_begin = col_ptr(k), col_ptr(k + 1) - 1
        i       = col_row_idx(ptr_begin)
        ncol(i) = ncol(i) + 1

      ENDDO

      m = ncol == 0
      n = .NOT. x

    ENDDO

ENDSUBROUTINE


  ! HEURISTICA DE BUSQUEDA LOCAL POR ELIMINACION Y REPARACION GREEDY 
  ! [Implementacion propia basada en la idea de Mejora de Cubrimiento.pdf (referencia n.7)]
  !
  ! - Parte de una solucion factible x
  !
  ! - Examina como maximo 1000 columnas seleccionadas por barrido, segun coste decreciente
  !
  ! - Genera cada vecina eliminando una columna y reparando con el Modo 2 (GREEDY_CONSTRUCT)
  !
  ! - Elimina redundantes (REMOVE_REDUNDANT) y conserva la mejor vecina si reduce el coste
  !
  ! - Realiza como maximo 1000 barridos y termina antes si no encuentra mejora
    
  SUBROUTINE LOCAL_SEARCH(x)
    LOGICAL, INTENT(INOUT) :: x(:)
    LOGICAL :: y(ncols), best_x(ncols)

    INTEGER :: j, k, sweep, ntested
    REAL(double_precision) :: z, z_trial


    DO sweep = 1, 1000
      best_x  = x
      z       = COST(x)
      ntested = 0

      DO k = 1, ncols
        j = cost_order(k)

        IF (.NOT. x(j)) CYCLE
        IF (ntested >= 1000) EXIT

        ntested = ntested + 1

        y    = x
        y(j) = .FALSE.

        CALL GREEDY_CONSTRUCT(2, y)
        CALL REMOVE_REDUNDANT(y)

        z_trial = COST(y)

        IF (z_trial < z - 1.0E-9_double_precision) THEN
          best_x = y
          z      = z_trial
        ENDIF

      ENDDO

      IF (ALL(best_x .EQV. x)) EXIT

      x = best_x

    ENDDO

  ENDSUBROUTINE


  ! SUBROUTINE PARA ESCRITURA DE RESULTADOS EN ARCHIVO SOL
  !
  ! - Escribe en el fichero de unidad sol_unit el nombre del metodo, 
  !   coste de x, tiempo de CPU, numero de columnas seleccionadas y
  !   comprobacion de la factibilidad
  !
  ! - Lista los indices de las columnas con x(j) = .TRUE., en grupos 
  !   de 14 para representacion compacta
  
  SUBROUTINE WRITE_SOL(sol_unit, method, x, cpu_time)
    INTEGER, INTENT(IN) :: sol_unit
    CHARACTER(*), INTENT(IN) :: method
    LOGICAL, INTENT(IN) :: x(:)
    REAL(double_precision), INTENT(IN) :: cpu_time

    INTEGER :: ncol(nrows), j, k


    CALL COMPUTE_COVERAGE(x, ncol)

    ! Comprobacion de factibilidad

    IF (ANY(ncol < 1)) THEN
      WRITE(*, '(A,A)') ' ERROR: Solucion NO factible del metodo ', TRIM(method)
      ERROR STOP 'La solucion obtenida no cubre todas las filas'

    ENDIF

    ! Escritura si la solucion es factible

    WRITE(sol_unit, '(/, A)') REPEAT('-', 104)
    WRITE(sol_unit, '(A)') ' ALGORITMO:   ' // TRIM(method)
    WRITE(sol_unit, '(A)') REPEAT('-', 104)
    WRITE(sol_unit, '(/, A, /)') ' x :'
    k = 0

    DO j = 1, ncols
      IF (.NOT. x(j)) CYCLE

      WRITE(sol_unit, '(I7)', ADVANcE = 'NO') j

      k = k + 1

      IF (MOD(k, 14) == 0) WRITE(sol_unit, *)

    ENDDO

    IF (MOD(k, 14) /= 0) WRITE(sol_unit, *)

    WRITE(sol_unit, '(/, A, F18.8)') ' z(x)                = ', COST(x)
    WRITE(sol_unit, '(A, F18.8)') ' Tiempo_CPU          = ', cpu_time
    WRITE(sol_unit, '(A)') ''
    WRITE(sol_unit, '(A, I18)') ' Num_var             = ', COUNT(x)
    WRITE(sol_unit, '(A)') ' Factibilidad        =               TRUE'

  ENDSUBROUTINE

ENDMODULE


!!! PROGRAMA PRINCIPAL

PROGRAM P1
  USE SET_COVERING

  IMPLICIT NONE

  CHARACTER(512), PARAMETER :: data_file = 'SCP19.dat'
  CHARACTER(512), PARAMETER :: sol_file = 'P1.sol'

  CHARACTER(20), PARAMETER :: methods(17) = [CHARACTER(20) :: &
    'G1var', 'G1v+R', 'G2var', 'G2v+R', &
    'G1row', 'G1r+R', 'G2row', 'G2r+R', &
    'G1var+LS', 'G1v+R+LS', 'G2var+LS', 'G2v+R+LS', &
    'G1row+LS', 'G1r+R+LS', 'G2row+LS', 'G2r+R+LS', &
    'R']

  INTEGER :: sol_unit, method_id
  LOGICAL, ALLOCATABLE :: x(:)
  
  REAL(double_precision) :: start_cpu, end_cpu


  ! Leemos los datos de forma dispersa

  CALL READ_DATA(TRIM(data_file))
  
  ALLOCATE(x(ncols))

  ! Abrimos archivo de resultados

  OPEN(NEWUNIT = sol_unit, FILE = TRIM(sol_file), STATUS = 'replace', AcTION = 'write')

  ! Escribimos la informacion de los datos leidos

  WRITE(sol_unit, '(A)') REPEAT('=', 104)
  WRITE(sol_unit, '(A)') '      PRACTICA 1: ALGORITMOS HEURISTICOS PARA EL SET COVERING PROBLEM - DANIEL RODRIGUEZ CALDERON'
  WRITE(sol_unit, '(A)') REPEAT('=', 104)
  WRITE(sol_unit, *)

  WRITE(sol_unit, '(A)') REPEAT('=', 104)
  WRITE(sol_unit, '(A)') ' DATOS DE ENTRADA y PARAMETROS DE EJECUCION  ('// TRIM(data_file) // ')'  
  WRITE(sol_unit, '(A)') REPEAT('=', 104)
  WRITE(sol_unit, '(/,A,I18)') ' m                 = ', nrows
  WRITE(sol_unit, '(A,I18)') ' n                 = ', ncols
  WRITE(sol_unit, '(A,I18)') ' nnz               = ', nnz

  WRITE(sol_unit, '(//,A)') REPEAT('=', 104)
  WRITE(sol_unit, '(A)') ' RESULTADOS DE CADA METODO'
  WRITE(sol_unit, '(A)') REPEAT('=', 104)

  DO method_id = 1, SIZE(methods)
    x = .FALSE.

    ! Medimos tiempo de CPU 

    CALL CPU_TIME(start_cpu)

    ! Seleccionamos metodo segun indice

    SELECT CASE (method_id)

    !! Metodos 1 a 8 (Obligatorios en P1-SET-COVER-HEUR.D1) - Construcciones Greedy y Redundantes (+R):
    
    !  1. G1var:  Maxima cobertura de filas descubiertas  
    !  2. G1v+R:  Maxima cobertura de filas descubiertas y eliminacion de redundantes  
    !  3. G2var:  Maxima cobertura de filas descubiertas por unidad de coste  
    !  4. G2v+R:  Maxima cobertura de filas descubiertas por unidad de coste y eliminacion de redundantes  

    !  5. G1row:  Fila con menos alternativas y menor coste  
    !  6. G1r+R:  Fila con menos alternativas y menor coste y eliminacion de redundantes  
    !  7. G2row:  Fila con menos alternativas y menor coste/cobertura    
    !  8. G2r+R:  Fila con menos alternativas y menor coste/cobertura y eliminacion de redundantes  

    CASE (1:8)
      CALL GREEDY_CONSTRUCT((method_id + 1) / 2, x)

      IF (MOD(method_id, 2) == 0) CALL REMOVE_REDUNDANT(x)

    !! Metodos 9 a 17 (Opcionales en P1-SET-COVER-HEUR.D1)
    
    !  9. G1var+LS:  Maxima cobertura de filas descubiertas y busqueda local 
    ! 10. G1v+R+LS:  Maxima cobertura de filas descubiertas, eliminacion de redundantes y busqueda local
    ! 11. G2var+LS:  Maxima cobertura de filas descubiertas por unidad de coste y busqueda local
    ! 12. G2v+R+LS:  Maxima cobertura de filas descubiertas por unidad de coste, eliminacion de redundantes 
    !                 y busqueda local

    ! 13. G1row+LS:  Fila con menos alternativas y menor coste, y busqueda local
    ! 14. G1r+R+LS:  Fila con menos alternativas y menor coste, eliminacion de redundantes y busqueda local
    ! 15. G2row+LS:  Fila con menos alternativas y menor coste/cobertura, y busqueda local
    ! 16. G2r+R+LS:  Fila con menos alternativas y menor coste/cobertura, eliminacion de redundantes y busqueda local

    CASE (9:16)
      CALL GREEDY_CONSTRUCT((method_id - 7) / 2, x)

      IF (MOD(method_id, 2) == 0) CALL REMOVE_REDUNDANT(x)

      CALL LOCAL_SEARCH(x)

    ! 17. R:  Eliminacion de redundantes desde solucion completa

    CASE (17)
      x = .TRUE.

      CALL REMOVE_REDUNDANT(x)

    END SELECT

    CALL CPU_TIME(end_cpu)

    ! Escritura de resultados de cada metodo en el archivo de salida

    CALL WRITE_SOL(sol_unit, TRIM(methods(method_id)), x, end_cpu - start_cpu)

  ENDDO

  CLOSE(sol_unit)

  ! Comprobacion de ejecucion al estilo del curso de programacion cientifica

  WRITE(*, '(A)') 'OK'

ENDPROGRAM
