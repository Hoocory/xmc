       SUBROUTINE rdaped(iocont, ioline, nmtval, nmelt, ncont, 
     &                   npseudo, nlines, tval, cont, cenerg,
     &                   conEl, conpt, consiz, pseudo, penerg, psupt,
     &                   psusiz, lineE, lineEm, lineEl, linpt,
     &                   linsiz, status)

       INTEGER nmtval, nmelt, ncont, npseudo, nlines

       REAL tval(nmtval), cont(ncont), cenerg(ncont)
       REAL pseudo(npseudo), penerg(npseudo)
       REAL lineE(nlines), lineEm(nlines)

       INTEGER conpt(nmelt, nmtval), consiz(nmelt, nmtval)
       INTEGER psupt(nmelt, nmtval), psusiz(nmelt, nmtval)
       INTEGER conEl(nmelt)
       INTEGER lineEl(nlines), linpt(nmtval), linsiz(nmtval)

       INTEGER iocont, ioline, status

C Subroutine to actually read the data from the APED style files. This
C routine assumes that the files are opened and pointed at the primary
C HDU.
C Arguments :
C       iocont    I       i: I/O channel for continuum file
C       ioline    I       i: I/O channel for line file
C       nmtval    I       i: number of tabulated temperatures
C       nmelt     I       i: number of tabulated elements
C       ncont     I       i: Total number of continuum bins
C       npseudo   I       i: Total number of pseudo-continuum bins
C       nlines    I       i: Total number of lines
C       tval      R       r: tabulated temperatures
C       cont      R       r: Tabulated continua
C       cenerg    R       r: Energies for tabulated continua
c       conEl     I       r: Atomic number for tabulated continuum and pseudo
C       conpt     I       r: Offsets in the cont array for each Z and kT
C       consiz    I       r: Sizes in the cont array for each Z and kT
C       pseudo    R       r: Tabulated pseudo-continua
C       penerg    R       r: Energies for tabulated pseudo-continua
C       psupt     I       r: Offsets in the pseudo array for each Z and kT
C       psusiz    I       r: Sizes in the pseudo array for each Z and kT
C       lineE     R       r: Tabulated line energies
C       lineEm    R       r: Tabulated line emissivities
C       lineEl    I       r: Tabulated line elements (matches abun list)
C       linpt     I       r: Offsets in the line arrays for each kT
C       linsiz    I       r: Sizes in the line arrays for each kT
C       status    I       r: Error status (0==OK)

      REAL keVtoA, KeVtoK
      PARAMETER(keVtoA=12.39854,keVtoK=1.16059e7)

      INTEGER itemp, ielt, nread, i, hdutyp
      INTEGER iptc, iptp, iptl, icol(7)

      LOGICAL qanyf

      CHARACTER comment*72, contxt*72, extnam*10
      CHARACTER contch(7)*10, linech(3)*10

      DATA contch /'N_Cont', 'E_Cont', 'Continuum', 'N_Pseudo',
     &             'E_Pseudo', 'Pseudo', 'Z' /
      DATA linech /'Lambda', 'Epsilon', 'Element'/


C First do the continuum file. Loop round the relevant extensions

      iptc = 1
      iptp = 1
      itemp = 0

      CALL ftmrhd(iocont, 1, hdutyp, status)

      DO WHILE ( status .EQ. 0 )

         CALL ftgkys(iocont, 'EXTNAME', extnam, comment, status)
         WRITE(contxt, '(a,i6)') 
     &    'Failed to read EXTNAME for temperature #', nmtval
         IF ( status .NE. 0 ) GOTO 999

         IF ( extnam .NE. 'EMISSIVITY' ) GOTO 100

         itemp = itemp + 1

C Get the temperature in this extension and convert to keV from K

         CALL ftgkye(iocont, 'TEMPERATURE', tval(itemp), comment, 
     &               status)
         WRITE(contxt, '(a,i6)') 
     &     'Failed to find TEMPERAT for temperature #', itemp
         IF ( status .NE. 0 ) GOTO 999

         tval(itemp) = tval(itemp) / keVtoK

C Get the column numbers we need for this extension

         DO i = 1, 7
            CALL ftgcno(iocont, .true., contch(i), icol(i), status)
            WRITE(contxt, '(a,a10,a,i6)') 
     &       'Failed to find ', contch(i), ' for temperature #', itemp
            IF ( status .NE. 0 ) GOTO 999
         ENDDO

C and loop round the elements

         DO ielt = 1, nmelt

C get the number of continuum values to read

            CALL ftgcvj(iocont, icol(1), ielt, 1, 1, 0, nread, qanyf, 
     &                  status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read N_cont ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

C read the energies and the continuum values

            CALL ftgcve(iocont, icol(2), ielt, 1, nread, 0., 
     &                  cenerg(iptc), qanyf, status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read E_Cont ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

            CALL ftgcve(iocont, icol(3), ielt, 1, nread, 1.e-31, 
     &                  cont(iptc), qanyf, status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read Continuum ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

C Set the pointer and size arrays and update the pointer

            conpt(ielt, itemp) = iptc
            consiz(ielt, itemp) = nread
            iptc = iptc + nread


C get the number of pseudo-continuum values to read

            CALL ftgcvj(iocont, icol(4), ielt, 1, 1, 0, nread, qanyf, 
     &                  status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read N_Pseudo ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

C read the energies and the pseudo-continuum values

            CALL ftgcve(iocont, icol(5), ielt, 1, nread, 0., 
     &                  penerg(iptp), qanyf, status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read E_Pseudo ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

            CALL ftgcve(iocont, icol(6), ielt, 1, nread, 1.e-31, 
     &                  pseudo(iptp), qanyf, status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read Pseudo ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

C Set the pointer and size arrays and update the pointer

            psupt(ielt, itemp) = iptp
            psusiz(ielt, itemp) = nread
            iptp = iptp + nread

c Get the atomic number for the element whose continuum and pseudo-continuum
c has just been read

            CALL ftgcvj(iocont, icol(7), ielt, 1, 1, 0, conEl(ielt), 
     &                  qanyf, status)
            WRITE(contxt,'(a,i6,i6)') 
     &        'Failed to read Z ', itemp, ielt
            IF ( status .NE. 0 ) GOTO 999

C End loop over elements

         ENDDO

 100     CONTINUE
         CALL ftmrhd(iocont, 1, hdutyp, status) 

C and end loop over temperatures (extensions)

      ENDDO
      status = 0

C Now repeat for the line file

      iptl = 1
      itemp = 0

      CALL ftmrhd(ioline, 1, hdutyp, status)

      DO WHILE ( status .EQ. 0 )

         CALL ftgkys(ioline, 'EXTNAME', extnam, comment, status)
         WRITE(contxt, '(a,i6)') 
     &    'Failed to read EXTNAME for temperature #', nmtval
         IF ( status .NE. 0 ) GOTO 999

         IF ( extnam .NE. 'EMISSIVITY' ) GOTO 200

         itemp = itemp + 1

C Get the column numbers we need for this extension

         DO i = 1, 3
            CALL ftgcno(ioline, .true., linech(i), icol(i), status)
            WRITE(contxt, '(a,a10,a,i6)') 
     &       'Failed to find ', linech(i), ' for temperature #', itemp
            IF ( status .NE. 0 ) GOTO 999
         ENDDO

C get the number of lines to read

         CALL ftgkyj(ioline, 'NAXIS2', nread, comment, status)
         WRITE(contxt, '(a,i6)')
     &    'Failed to read NAXIS2 for temperature #', i
         IF ( status .NE. 0 ) GOTO 999

C read the line energies, emissivities, and elements.

         CALL ftgcve(ioline, icol(1), 1, 1, nread, 0., 
     &               lineE(iptl), qanyf, status)
         WRITE(contxt,'(a,i6)') 
     &     'Failed to read Lambda ', itemp
         IF ( status .NE. 0 ) GOTO 999

         CALL ftgcve(ioline, icol(2), 1, 1, nread, 0., 
     &               lineEm(iptl), qanyf, status)
         WRITE(contxt,'(a,i6)') 
     &     'Failed to read epsilon ', itemp
         IF ( status .NE. 0 ) GOTO 999

         CALL ftgcvj(ioline, icol(3), 1, 1, nread, 0., 
     &               lineEl(iptl), qanyf, status)
         WRITE(contxt,'(a,i6)') 
     &     'Failed to read Element ', itemp
         IF ( status .NE. 0 ) GOTO 999

C Current lineE are in wavelength (Angstrom) so convert to keV.

         DO i = 1, nread
            lineE(iptl+i-1) = keVtoA/lineE(iptl+i-1)
         ENDDO

C Set the pointer and size arrays and update the pointer

         linpt(itemp) = iptl
         linsiz(itemp) = nread
         iptl = iptl + nread

C and end loop over temperatures (extensions)

 200     CONTINUE
         CALL ftmrhd(ioline, 1, hdutyp, status)

      ENDDO
      status = 0

 999  CONTINUE
      IF ( status .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
         WRITE(contxt, '(a,i4)') 'Error in RDAPED : status = ', status
         CALL xwrite(contxt, 10)
      ENDIF

      RETURN
      END
